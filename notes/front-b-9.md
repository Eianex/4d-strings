# Frente B-9 · El 2ᵇ es la paridad de I, y exactamente 3 copias obligan a I = A₂(2)³

Registros R1280–R1286 (issue #606). Autor `opus-5.5-high`, 17 de diciembre de 2026. Código:
[`src/strings4d/front_b9.py`](../src/strings4d/front_b9.py); pruebas:
[`tests/test_front_b9.py`](../tests/test_front_b9.py) (las rápidas tardan unos 5 s; recalcular la red
del marco de giro de A₅⁴D₄ necesita `STRINGS4D_SLOW=1`); Lean:
[`lean/FourDStrings/FrontB9.lean`](../lean/FourDStrings/FrontB9.lean), sin `sorry`. Continúa
[front-b-8.md](front-b-8.md) (R1270–R1276).

## La idea en cinco frases

1. **El número de copias es 3 × 2ᵇ, y b es una paridad.** Si una regla de consistencia estándar
   (el ajuste de niveles: p·θ³p par) se cumple, entonces b > 0 si y solo si la red I tiene algún
   vector de norma 2 módulo 4. Con b = 0, todas las normas de I son múltiplos de 4.
2. **Por eso las raíces de nivel 1 obligan a b > 0.** Una raíz tiene norma 2. Más en general, un
   grupo gauge visible en I con nivel impar k tiene una «co-raíz» de norma 2k ≡ 2 (mod 4). La
   pregunta de R1274 queda así resuelta en una mitad. La otra mitad («b > 0 ⇒ raíces de nivel 1»)
   no se sigue de la aritmética y sigue abierta.
3. **Con b = 0 solo hay dos redes posibles**, para cualquier red de Niemeier y cualquier plano:
   I = A₂(2)³ (D₁ = 3) o I = E₆*(6) (D₁ = 1). Ya no son dos ejemplos de front-b-8: son las únicas.
4. **Por tanto la otra mitad de R1263 también es un teorema cuando b = 0.** Hay quiralidad si y
   solo si D₁ = 3, y entonces cada candidato tiene exactamente 27 estados sin masa. «Exactamente 3
   copias quirales» equivale a «I = A₂(2)³».
5. **Consecuencia dura para el Modelo Estándar.** En I = A₂(2)³ los únicos grupos no abelianos
   visibles son un SU(3) de nivel 6 por plano, y bajo ellos las familias son (3, 3, 3): solo
   tripletes, ningún antitriplete. **Con exactamente 3 copias, el color del Modelo Estándar no
   puede ser visible en I.** La salida es romper una hipótesis: es justo lo que hace front-a-5 con
   el elemento de Weyl de A₅⁴D₄.

| Registro | Contenido | Confianza |
|---|---|---|
| R1280 | Lema de paridad: con p·θ³p par, todo w ∈ I* con 2w ∈ I cumple w² ∈ ℤ | demostración en papel (núcleo en Lean) + código en 8 clases; la hipótesis es necesaria (contraejemplo en A₅⁴D₄) |
| R1281 | **b > 0 ⇔ I tiene un vector de norma 2 mod 4**; raíces de nivel 1 ⇒ b > 0; nivel impar ⇒ b > 0 | demostración en papel (pasos enteros en Lean) + código |
| R1282 | b = 0 ⇒ I = A₂(2)³ o E₆*(6), en cualquier red | demostración en papel + código exacto (E₈, E₆) |
| R1283 | b = 0: quiral ⇔ D₁ = 3, con 8 × 27 estados; b > 0 sigue abierto | demostración (con R1271, R1273, R1282) |
| R1284 | En A₂(2)³ con desplazamiento quiral, lo visible es SU(3)₆³ y las familias son (3, 3, 3) | código exacto, clasificación completa |
| R1285 | No-go: 3 copias exactas + color visible en I son incompatibles; salidas posibles | consecuencia de R1284 + argumento físico sobre el resto del espectro |
| R1286 | Conjetura: b > 0 ⇔ algún factor gauge visible de nivel impar | idea por comprobar |

## 1. Lo básico

Usamos el mismo modelo que en front-b-7 y front-b-8:

* **Γ** es la red par autodual de signatura (22, 6) de la cuerda heterótica sin geometría.
* **θ = g ⊕ θ_R** es el giro de orden 6: forma 6A a la izquierda y Z6-II (planos girados ⅙, ⅓, ½)
  a la derecha.
* **I = Γ^θ** es la red de los vectores que θ deja quietos. Tiene dimensión 6 y es definida
  positiva.
* **I\*** es su dual. Se cumple π_I(Γ) = I*: al proyectar Γ sobre el espacio de I se obtiene
  exactamente I*.
* **D₁** es el número de copias del sector ⅙. Por la fórmula de Narain–Sarmadi–Vafa,
  D₁² · det I = 15 552 = 2⁶ · 3⁵. Además D₁ divide a 12, así que D₁ = 3ᶜ · 2ᵇ con c, b pequeños.
  Ejemplo: en Leech quiral, det I = 1728 y D₁² = 15 552 / 1728 = 9, D₁ = 3, b = 0.
* **Qué es b** (R1274). b = 0 si y solo si todos los productos escalares de I son pares, es decir,
  I = J(2): I es otra red J con todas las longitudes multiplicadas por √2 (los productos por 2).

**La hipótesis (H1).** Para todo p ∈ Γ, el número p·θ³p es par. Es la condición para que el
operador que representa θ en la cuerda tenga orden 6 y no 12: θ³ es una involución, y si p·θ³p
fuera impar para algún p, la versión «estándar» de θ en el espacio de estados tendría orden doble.
Esto se discute, por ejemplo, en J. A. Harvey y G. W. Moore, arXiv:1707.08888. El repositorio
comprueba H1 en todos sus modelos (función `GluedModel.g_cubed_even`). Hay una excepción conocida:
en el marco de giro de A₅⁴D₄ (front-a-4, R1136), el levantamiento estándar tiene orden 12 y hay que
corregirlo con fases. Ese caso falla H1, y lo usamos abajo como contraejemplo de control.

**Un recordatorio sobre «nivel».** Un grupo gauge no abeliano de una cuerda tiene un número entero,
el nivel k. Las raíces «de la red» tienen norma 2 y dan nivel 1. El SU(2) diagonal en d copias da
nivel d. En la red I, el factor deja una **co-raíz**, un vector de I de norma 2k. ¿Por qué está en
I? Las cargas de todos los estados (sin torcer, también los masivos) llenan I*, y las etiquetas de
Dynkin p·α^∨ deben ser enteras, así que α^∨ está en el dual de I*, que es I.

## 2. R1280: el lema de paridad

**Enunciado.** Supongamos H1. Si w ∈ I* y 2w ∈ I, entonces w² es entero.

**Demostración (cuatro líneas).**

1. Como π_I(Γ) = I*, hay un x₀ ∈ Γ con π_I(x₀) = w.
2. y = x₀ + θ²x₀ + θ⁴x₀ queda quieto por θ², y π_I(y) = 3w. Como 2w ∈ I ⊂ Γ, x = y − 2w también
   queda quieto por θ² y cumple π_I(x) = w.
3. En los vectores que θ² deja quietos, θ es una involución (θ² = 1). Así que x = w + u, con θw = w
   y θu = −u, y θ³x = θx = w − u.
4. x² = w² + u² es par (Γ es par) y x·θ³x = w² − u² es par (H1). Sumando: 2w² es par, así que w²
   es entero.

*(El paso aritmético, «si a + b y a − b son pares, a es entero», está en Lean:
`half_sum_integral`. Comprobado con código en las ocho clases: `test_r1280_*`.)*

**La hipótesis es necesaria.** En el marco de giro de A₅⁴D₄, donde H1 falla, la red es
I = A₁ ⊕ A₂ ⊕ A₂(2) ⊕ ⟨6⟩ (D₁ = 6). Su raíz r de A₁ cumple r/2 ∈ I* y (r/2)² = ½, que no es
entero. *(Código, `test_r1281_hypothesis_is_needed`; se recalcula desde el modelo con
`STRINGS4D_SLOW=1`.)*

## 3. R1281: b es la paridad de I

**Teorema.** Con H1: **b > 0 si y solo si I tiene un vector de norma ≡ 2 (mod 4).** Dicho de otro
modo: b = 0 si y solo si I = J(2) con J **par**.

* *(⇐)* Si b = 0, todo x ∈ I tiene x/2 ∈ I*. Por el lema, (x/2)² = x²/4 es entero: x² es múltiplo
  de 4.
* *(⇒)* Si b > 0, hay x, y ∈ I con x·y impar. Si x² o y² ya son 2 mod 4, hemos terminado. Si no,
  (x + y)² = x² + y² + 2x·y = 0 + 0 + 2·(impar) ≡ 2 (mod 4). *(Lean: `sum_norm_two_mod_four`.)*

**Corolarios.**

* **Raíces de nivel 1 ⇒ b > 0.** Una raíz tiene norma 2 ≡ 2 (mod 4). Es la mitad de R1274, ahora
  demostrada para cualquier red con H1. *(Lean: `four_dvd_not_two`.)*
* **Cualquier nivel impar ⇒ b > 0.** Un factor gauge con su álgebra de Cartan en I y nivel k impar
  (1 o 3, por ejemplo) tiene una co-raíz de norma 2k ≡ 2 (mod 4) en I. *(Lean: `odd_level_coroot`.)*
  Así que, con exactamente 3 copias (b = 0), **todos los factores visibles en I tienen nivel par**.

**En las ocho clases** *(código)*:

| red | clase | D₁ | b | ¿vector de norma 2 mod 4? | raíces de I |
|---|---|---|---|---|---|
| Leech | det 1728 | 3 | 0 | no | 0 |
| Leech | det 15552 | 1 | 0 | no | 0 |
| N(A₁²⁴) | (1,1,2,3,3,6) | 6 | 1 | sí | 4 |
| N(A₁²⁴) | (6,6) | 1 | 0 | no | 0 |
| N(A₁²⁴) | (1,3,6,6) | 2 | 1 | sí | 2 |
| N(A₁²⁴) | (2,2,6,6) | 3 | 0 | no | 0 |
| N(A₂¹²) | (6) | 1 | 0 | no | 0 |
| N(A₂¹²) | (1,3,6) | 4 | 2 | sí | 6 |

**Lo que no se sigue.** La implicación «b > 0 ⇒ raíces de nivel 1» de R1274 no es consecuencia de
la aritmética. Solo sabemos que, si b > 0, I tiene un vector de norma 2, 6, 10, … La lectura física
más natural (R1286, conjetura) es: **b > 0 si y solo si sobrevive algún factor visible de nivel
impar**. En las ocho clases, los niveles impares (los ciclos de longitud 1 y 3) aparecen siempre
junto con uno de nivel 1. Por eso la observación de front-b-8 se veía como «raíces». Un ejemplo
con un 3-ciclo y sin 1-ciclos distinguiría las dos versiones. No lo he buscado (habría sido un
barrido).

## 4. R1282: con b = 0 solo hay dos redes

**Teorema.** Con H1 y b = 0, I es A₂(2)³ (si D₁ = 3) o E₆*(6) (si D₁ = 1), en cualquier red de
Niemeier y con cualquier plano.

**Demostración.**

* Por R1281, I = J(2) con J par. Por R1270 (6I* ⊂ I), 3J* ⊂ J: el «grupo de pegado» J*/J solo
  tiene piezas ℤ/3. Además det J = det I / 2⁶ = 243 / D₁², y D₁ ∈ {1, 3}. Así que det J = 243 o 27.
  *(Lean: `b_zero_dets`.)*
* **Un hecho auxiliar.** Para un x ∈ J*, 3x ∈ J da x² ∈ ⅓ℤ, y (3x)² par da x² ∈ (2/9)ℤ. Juntos dan
  x² ∈ (2/3)ℤ. Es decir, J*(3) (J* con los productos multiplicados por 3) es otra vez una red par.
* **det J = 243.** J*(3) es par, de dimensión 6 y det 3⁶/243 = 3. Una red así se pega con A₂ (sus
  grupos de pegado ℤ/3 tienen normas 4/3 y 2/3, que suman 2) y da una red par unimodular de
  dimensión 8. Esa red es E₈ (es la única; Conway–Sloane, SPLAG, cap. 16). Por tanto J*(3) es el
  complemento de un A₂ dentro de E₈. *(Código: fijada una raíz r de E₈, los 56 complementos de
  ⟨r, s⟩ con r·s = −1 tienen det 3 y 72 raíces, es decir, son E₆. El grupo de Weyl de E₈ es
  transitivo en las raíces, un hecho estándar.)* Así que J*(3) = E₆, J = E₆*(3) e I = E₆*(6).
* **det J = 27.** J*/J = (ℤ/3)³. Su forma cuadrática es no degenerada en dimensión 3 sobre 𝔽₃, y
  por Chevalley–Warning (ya en Lean, front-b-8) tiene un vector isótropo. Añadir ese vector a J da
  una red par de det 3, que es E₆ por el paso anterior. Así que J es una subred de índice 3 de E₆.
  *(Código: de las 364 subredes de índice 3 de E₆, exactamente 40 tienen J*/J = (ℤ/3)³, y las 40
  son A₂³: 18 raíces que generan la red.)* Por tanto I = A₂(2)³.

**Lectura.** Las dos formas sin raíces de front-b-8 no eran dos ejemplos: **son las únicas redes
posibles con b = 0**. La diferencia entre ellas es el pegado de E₆, que en front-b-8 ya vimos que
se traga la dirección quiral.

## 5. R1283: la otra mitad de R1263, para b = 0

Juntando R1271 (sin 3 en D₁ no hay quiralidad), R1282 y R1273 (en A₂(2)³ cada candidato tiene 27
estados de norma ⅓):

> **Con H1 y b = 0, el sector ⅙ es quiral si y solo si D₁ = 3. En ese caso hay exactamente 8 cosets
> candidatos, cada uno con 27 = 3³ estados sin masa, en cualquier red y con cualquier plano.**

Así, **«exactamente 3 copias quirales» equivale a «I = A₂(2)³»**. Es una caracterización
geométrica cerrada: tres planos hexagonales independientes.

*(Demostración. Lo que queda abierto es el caso b > 0, con D₁ = 6 o 12. Allí no hay estructura
J(2) y el argumento no funciona. La clase con D₁ = 6 está comprobada con código en front-b-8. No
he intentado la vía de la transformación S: con b = 0 ya no hace falta.)*

## 6. R1284: qué grupo gauge cabe con exactamente 3 copias

Tomamos I = A₂(2)³ con un desplazamiento quiral h y sus 27 estados sin masa p, de norma ⅓. Cada p es
un vértice de «agujero profundo» en cada plano (front-b-8 §5). Buscamos todos los factores gauge no
abelianos que cumplan:

* (H2) su álgebra de Cartan está dentro de I ⊗ ℝ. Es cierto para acciones «de permutación», como
  en N(A₁²⁴) y N(A₂¹²), donde el nivel es la longitud del ciclo. Es falso para elementos de Weyl
  interiores, como en A₅⁴D₄;
* la co-raíz está en I y su producto con h es entero: si no, el factor no actúa sobre el sector
  torcido;
* los estados de un mismo multiplete tienen las mismas cargas en las direcciones perpendiculares
  al factor (esas U(1) conmutan con él).

**Por qué la búsqueda es completa.** Los 27 estados generan todo I ⊗ ℝ. Un factor que no actuara
sobre ninguno tendría co-raíces perpendiculares a todo, es decir, nulas. Así que cada factor mueve
algún estado a otro, y **sus raíces son diferencias de estados**. Solo hay 702 diferencias:
la búsqueda es finita y exhaustiva, no un barrido.

**Resultado** *(código exacto, `test_r1284_*`)*:

* De las 702 diferencias, solo 18 dan un SU(2) consistente. Las 18 están dentro de un solo plano,
  con nivel 6 (co-raíz de norma 12): son las raíces de un **SU(3) de nivel 6 por plano**.
* Los SU(3) consistentes son exactamente esos tres. Bajo cada uno, los 27 estados forman **9
  tripletes, o 9 antitripletes, pero nunca ambos**. El signo depende del plano y del signo de h.
* Lo que **no** sirve:
  * el SU(3) de nivel 2 de cada hexágono (co-raíces de norma 4): todo desplazamiento quiral lo
    rompe, porque su producto con h no es entero;
  * los SU(3) diagonales entre dos o tres planos, de niveles 4 y 6: sus etiquetas de Dynkin parecen
    descomponerse bien (en un caso, incluso como un 27 de E₆: 3 tripletes, 3 antitripletes y 9
    singletes). Pero agrupan en un mismo «multiplete» estados con cargas distintas en las
    direcciones perpendiculares, y eso es imposible para un grupo de verdad. *(Comprobado.)*

Así que **el grupo no abeliano máximo visible es SU(3)₆ × SU(3)₆ × SU(3)₆, y cada copia de la
familia es (3, 3, 3)**: un triplete de cada plano, 3 × 3 × 3 = 27. Es la simetría que front-b-8
R1275 intuía con el toro U(1)⁶. Ahora es una clasificación, y además el nivel queda fijado en 6.

## 7. R1285: el no-go y la diana para front-a

**El no-go.** Supongamos H1, H2, exactamente 3 copias quirales (b = 0, D₁ = 3) y familias del
sector ⅙. Entonces el SU(3) de color solo puede ser el SU(3)₆ de un plano. Bajo él, los 27 estados
de cada copia son 9 tripletes y ningún antitriplete. Pero una familia del Modelo Estándar, escrita
con todos los campos de quiralidad izquierda, tiene tripletes (el doblete de quarks Q) y
antitripletes (u^c y d^c). El sector sin torcer es vectorial y el sector ½ solo da 9 estados
(front-a-3), así que no pueden aportar los antiquarks que faltan. **No hay familias del Modelo
Estándar visibles en I con exactamente 3 copias.** En consecuencia, no hay ningún k_Y que
calcular. Solo como referencia: con SU(3)₆ y un SU(2)₆ de otro plano (k₃ = k₂ = 6), la unificación
estándar sin²θ_W = 3/8 pediría k_Y = (5/3) · 6 = 10.

*(Confianza: la clasificación es código exacto. La lectura «no hay familias SM» es un argumento
físico corto que depende de H2 y de que las familias vengan del sector ⅙. No rechazamos modelos por
tener estados extra; aquí el problema es que **faltan** antiquarks de la quiralidad correcta.)*

**Las salidas, y lo que significan para front-a.**

1. **b > 0**: 6 o 12 copias, con factores de nivel impar, por ejemplo de nivel 1. Es el
   intercambio que ya se veía en front-b-8. Por el principio de mente abierta, 6 o 12 copias no son
   un defecto. Es una pregunta abierta.
2. **Romper H1/H2**: elementos cuyo levantamiento estándar tiene orden 12 y cuyo grupo gauge tiene
   rango mayor que 6, porque el álgebra invariante tiene Cartan fuera de I. **Es exactamente el
   elemento de Weyl de A₅⁴D₄**, que en el marco de giro tiene I = A₁ ⊕ A₂ ⊕ A₂(2) ⊕ ⟨6⟩ y viola el
   lema de paridad. Front-a-5, que intenta SU(3) × SU(2) × U(1) dentro de un SU(6) de A₅⁴D₄, va por
   la única puerta que este teorema deja abierta sin cambiar el número de copias.

**Advertencia para front-a-5.** En ese marco no se aplica la cuenta de copias de front-b-8 (D₁
depende del marco, R1136). El número de familias habrá que leerlo del espectro, no de D₁.

## 8. Qué es prometedor y qué no

* **Prometedor.**
  * R1274 pasa de «observado 8/8» a una frase limpia: *b es la paridad de I*.
  * La equivalencia «exactamente 3 copias quirales ⇔ I = A₂(2)³» es general: tres hexágonos
    independientes.
  * La familia (3, 3, 3) de SU(3)₆³ es la única estructura no abeliana posible ahí. Es elegante, pero
    no es el Modelo Estándar.
* **Callejón cerrado.** Buscar el Modelo Estándar con niveles ≥ 2 **dentro de I** en los modelos
  de permutación con 3 copias exactas: el no-go R1285 lo cierra. La pista de front-b-8 («nivel ≥ 2
  basta») era demasiado optimista. El nivel 2 se rompe con el desplazamiento quiral, y el 4
  diagonal es inconsistente.
* **Abierto.**
  * La suficiencia con b > 0.
  * La conjetura R1286, sobre los niveles impares.
  * Rehacer la teoría de copias en el «marco de desplazamiento», que es el relevante para A₅⁴D₄.

## 9. Siguiente paso concreto

1. **front-b-10**: la teoría de R1270–R1283 para elementos de Weyl interiores, con fases de
   levantamiento, en el marco de desplazamiento. ¿Qué sustituye a D₁ = 3 · 2ᵇ cuando el grupo gauge
   tiene rango 22? Es lo que necesita front-a-5 para contar familias sin depender del marco.
2. Comprobar o refutar R1286 con un plano que conserve un 3-ciclo sin 1-ciclos, si existe. Hay que
   razonarlo a partir de los ciclos de 6A, no buscarlo por barrido.
3. Suficiencia con b > 0 (D₁ = 6, 12), quizá con la transformación S.

## Referencias

* K. S. Narain, M. H. Sarmadi, C. Vafa, *Asymmetric orbifolds*, Nucl. Phys. B 288 (1987) 551–577,
  doi:10.1016/0550-3213(87)90228-8 (fórmula de las degeneraciones, ya usada en front-b-7/8).
* J. A. Harvey, G. W. Moore, *An Uplifting Discussion of T-Duality*, arXiv:1707.08888 (la condición
  módulo 2 para levantar un automorfismo de la red sin duplicar su orden; comprobado que el
  artículo trata esa condición).
* J. H. Conway, N. J. A. Sloane, *Sphere Packings, Lattices and Groups*, cap. 16 (redes pares
  unimodulares en dimensión 8: solo E₈; ya citado en niemeier-a1-z6ii).
* J.-P. Serre, *A Course in Arithmetic*, cap. I §2 (Chevalley–Warning; ya citado en front-b-8).
