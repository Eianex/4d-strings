> **Nota del 31 de diciembre de 2026, integración 104.** Registrado como R17017 a R17020. La ley está congelada: la línea de B4 no entra en core-law.

**NO HAY ESCAPE: «4» SIGUE EN EL TEXTO, CON LAS MISMAS CONDICIONES. LOS PASOS 3 Y 4 DE 4.3 AGUANTAN; AL PASO 4 LE FALTA UNA LÍNEA (campos sin partícula), Y TIENE UNA PRUEBA MÁS CORTA, SIN ETIQUETAS.**

- **Eslabón de la ley:** 10 → 4, el descarte del 8 (4.2 y 4.3, pasos 3 y 4, de core-final @ a84e41ce).
- **Impuesto:** la lista, los lemas 1 a 10 y el paso 6, tal como están; en particular (O), (P), (U) y (A0).
- **Deducido:** cuántos campos de dos índices pueden pagar, a qué se unen y que ninguno paga.
- **Seguir o cerrar:** se cierra este ataque. *Es del mismo modelo que el autor: no vale por una lectura de Astra.*
- **Decisión en 4D que cambia:** ninguna; se puede seguir diciendo «4», y si caen (A0) o (U), «4 u 8».

# core-review43: el paso que separa «4» de «4 u 8» (4.3, pasos 3 y 4)

## El veredicto, por pasos

1. **La deuda.** En 8 dimensiones, el color y la débil dejan una suma sin pagar.
2. **Quién puede pagarla.** Solo una partícula con dos índices antisimétricos, B. Un índice sale de cada lado de la cuerda; por eso cada B viene con su gravitón, hecho de los mismos estados.
3. **A qué se une.** B se une al color tanto como su gravitón tira de él. El gravitón tira del color: luego B se une al color.
4. **Cuántas.** Aunque hubiera varias, solo una combinación toca a gluones y W; las demás no aparecen en ningún choque con ellos.
5. **Por qué no paga.** Al pagar la suma del color con la débil, esa B estropea la suma del color consigo mismo, que estaba en paz. Nadie paga: fuera el 8.
6. **Mi mejor intento de escape.** Un campo que no es ninguna partícula, y que por eso no se ve en ningún choque, parece pagar la cuenta exacta. Falla: dos ondas de la débil ya no podrían cruzarse. *El texto no lo decía: hace falta una línea.*

**Confianza:** a mano, con un programa exacto de segundos para las uniones, el tirón entre gravitones y el intento de escape. Un autor, sin lector.

---

## Parte A. Derivación propia, escrita antes de abrir 4.2 y 4.3

*Leído hasta aquí de core-final @ a84e41ce: la página del propietario, la lista (sección 0), los enunciados de los lemas, el lema 8 y la tabla de suposiciones. La página del propietario ya cuenta la idea («uno por cada gravitón»), así que la derivación es propia, pero no a ciegas.*

1. **Qué campos sin masa hay en D = 8.** Los transversales son 6. Un lado (1, 24), con k = 0: su mitad sin masa es una vibración αⁱ (el 6) o un escalar. El lado (1/2, 12), con k = 1: su mitad es el 6, un escalar o un medio giro (4 o 4̄). Dos índices antisimétricos (el 15) solo salen de 6 ⊗ 6. Del lado de 24 no sale medio giro: no hay más formas. Tres o más índices: no caben. La forma de cuatro índices es la misma partícula 15 (6 − 2 = 4).
2. **Quién puede pagar.** Falta N·tr C³·tr W². Para pagarla con términos locales, tr W² o tr C³ ha de ser, sobre soluciones, la derivada de algo que respete las cargas. A segundo orden en W, eso pide una 3-forma lineal, cerrada e invariante de una partícula sin masa: solo la da el 15. Con tr C³ (5-forma), otra vez el 15. Un escalar con derivadas solo compensa cargas abelianas: C y W no lo son. Una B con masa no puede llevar la regla λ dW, porque su masa la rompe.
3. **A qué se une.** Programa exacto (core_review43.py, A): entre un campo e ⊗ f y dos fuerzas iguales hay 4 uniones; 3 son del gravitón y del escalar, y 1 del 15. Es la de B con el Chern-Simons. La relatividad sola no liga su número k al número g con que tira el gravitón.
4. **Lo que los liga.** Si el índice del lado de 24 solo se lee a través de ∂X, la unión es (e·p) × (lo que diga el otro lado). Quedan 2, y en ellas **k = g, para cada pareja gravitón y B**, sin usar etiquetas (programa, B).
5. **Cuántos.** El tirón g es el mismo para todas las cuerdas que chocan entre sí (regla blanda, D ≥ 5). Luego cada B, sean las que sean, se une a C y a W con la misma proporción. La suma tr C³ tr C² no debía nada: Σ g_r x_r = 0. Lo que pagan en tr C³ tr W² es la misma suma: **0, con cualquier número de B** (programa, C). No hace falta contar gravitones.
6. **Uniones de orden cero sin par.** B tr C³ como contacto a orden cero tiene el índice del lado de 24 pegado a un ε, no a un momento: por 4 no existe. Así tampoco paga una B cuya regla cambie a un lazo.
7. **Dónde está el riesgo, dicho antes de comparar.** Todo cuelga del punto 4. Sin él hay un contenido que cierra las sumas: **un gravitón y una sola B, con dB + CS(W) y sin CS(C)**, más B tr C³ a un lazo. Es una teoría de campos corriente. Pregunta para el texto: ¿qué frase obliga a k = g?

*(Fin de lo escrito en a931e39d, antes de leer 4.2 y 4.3.)*

## Parte B. Comparación con el texto

**Lo que coincide.** Los campos (1), quién paga (2), el riesgo (7) y el resultado. Mi punto 4 es el «cada índice sale de un lado distinto» del paso 3. El escape de mi punto 7 es justo la entrada (v, g) que ese paso prohíbe.

**Correcciones a mi parte A.** El punto 5 citaba la regla blanda para fuerzas sin masa; el texto solo la da allí para j = 1, y para el gravitón hay que sacarla de (A0), como hace el paso 4. El punto 6 da por hecho que ∂X es la única lectura del índice también con cuatro patas; no lo he probado. La prueba de B2 no usa ninguno de los dos.

### B1. Paso 3: ¿puede faltar la entrada (v a la izquierda, g a la derecha)?
He rehecho la cuenta de pesos para una fuerza de tipo L. El índice v de la izquierda solo lo crea ∂X^v, porque el lado de 24 no tiene giro propio.
- **Peso 3, sin 𝒢:** hacen falta ∂X^v y dos momentos (z y u): tres X y un resto con color de peso mayor que 0. No cabe.
- **Peso 2, con 𝒢:** 𝒢 da un momento por p·α, y p·v = 0. El único X del campo no puede crear v y dar además el otro momento.
- **Peso 1, segundo orden:** al reflejar solo X^v, el campo no cambia y la entrada cambia de signo. Es cero.

**Sale.** El programa (A, B) da el cuadro completo: 4 uniones; si la izquierda solo se lee por el momento quedan 2, y en ellas B y el gravitón llevan el mismo número. *No he rehecho la cuenta del tipo R, y no hace falta:* la débil también es de tipo L. En el lado de 12, una fuerza sería un trío de campos de peso 1/2, que son fermiones libres. Un doblete pesa entonces al menos 3/16, y a un quark sin masa le queda 1/8. *(Línea nueva; el texto no la necesita.)*

### B2. Paso 4: una prueba más corta, sin etiquetas ni (J)
1. h_x y B_x son los mismos estados; x recorre un espacio real con norma positiva. Φ_a es el tirón de h_a sobre ellos: identidad en los dos índices (lema 4, sin masa).
2. El vértice de tres gravitones con dos momentos es uno solo, un cuadrado (programa, D). Es simétrico en las tres patas: g(a, b, c) = (Φ_a)_bc.
3. Sea m_a el tirón de h_a sobre los gluones. Por (P), m ≠ 0. Es el mismo sobre los W, porque un quark siente las dos fuerzas y los hace chocar.
4. Sea A(x) un choque con un solo h_x o B_x, gluones y W. Con un h_a blando, como en el texto, Φ_a A = m_a A. El residuo en el polo de un gluon es proporcional a m; luego también Φ_a m = m_a m.
5. Si y es perpendicular a m: g(m, y, w) = (Φ_y m)·w = (y·m)(m·w) = 0. Así que Φ_m y = 0.
6. Pero también Φ_m A = (m·m) A. Entonces (m·m) A(y) = A(Φ_m y) = 0. **Solo la B de m toca a gluones y W, en uniones y en contactos, haya los campos que haya.**

*Qué mejora:* no hay que diagonalizar Φ, ni decir «un mundo, una etiqueta», ni que los gluones estén en un estado propio. El control de Astra con dos B cae en 6: la segunda no puede tener el contacto con tres gluones. El texto llega a lo mismo y no es falso.

### B3. ¿Y los campos no vistos, o de otra clase?
| Campo | Por qué no paga |
|---|---|
| Otra B, de otro mundo | B2 |
| Tres o más índices | no caben en un lado de 24 y otro de 12; en otro mundo, el gravitón m no tira de ellos con el mismo número, y no aparecen en choques con gluones y W |
| Cuatro índices | es la misma partícula B |
| Escalar con derivadas | solo compensa cargas que conmutan |
| Cuerda con masa que se hace ligera | (U) lee el fondo con sus partículas sin masa exactas; con masa, una B no puede llevar la regla λ dW |
| **Campo sin partícula** | **no está en el texto: B4** |

(T) hace lo suyo en el paso 3: quien se une a dos W entra en los polos de sus choques, y es visto.

### B4. El ataque con una construcción
El paso 4 dice: si un campo no aparece en ningún choque, S₀ no tiene términos suyos con gluones y W. **Para un campo sin partícula eso no se sigue.**

**La construcción.** Un par (b, K), de 2 y 5 índices, con S₀ = K ∧ (db + CS(W)) y δb = −tr(λ dW). No tiene partículas. A un lazo se añade (N/12) b ∧ tr C³. El gravitón y su B quedan como estaban. Al cambiar la polarización de W, el término paga exactamente (programa, E).

**Por qué cae, a orden más bajo.** La ecuación de K es db = −CS(W), y pide tr W² = 0. Dos ondas cualesquiera de W no la cumplen: no podrían cruzarse. Contra la fila 2.

**En general.** Si S₀ tiene un campo con la regla λ dW y sin partícula, su H lineal es cero sobre soluciones. A segundo orden, tr W² = dJ, con J local e invariante. Para dos ondas con q = p₁ + p₂ y q² = 0, las J posibles que he formado son (p₂·ζ₁) p₁∧p₂∧ζ₂ y su espejo, y las dos dan q ∧ J = 0; pero F₁ ∧ F₂ ≠ 0. *(A mano; la lista de J no está probada completa.)* Con un contacto b ∧ tr C³ en S₀ pasa lo mismo con tres ondas de color.

**Segunda razón, independiente.** Quitado el par, lo que añade el lazo es b = −(i_q CS)/q². Tiene un polo en q² = 0 que no se anula (programa, E) y que no es de ninguna partícula. Contra (U), y contra la segunda mitad de (A0), que pide que sea local.

**Texto propuesto para el paso 4, tras «no rule made only of C and W»:** *"A field with no particle does not escape: if it had the rule λ dW, or a contact with tr C³, its own equation would ask tr W², or tr C³, to be exact on every solution, and generic waves could not cross (2); and its payment would have a pole at q² = 0 with no particle, against (U)."* **No es una frase más de la cuenta:** usa la fila 2, (U) y (A0).

### B5. 4.2, de paso
Las cuentas de sitio salen: 12 − 6 − 3 = 3; SU(3) solo con k = 1; el octeto pesa al menos 1 y el triplete 1/3, con 1/8 y 1/2 disponibles. En 24 + 12, el gluon es del lado de 24. *No he rehecho la parte de J₀ + J̄₀.*

## Estado y límites

| Afirmación | Estado |
|---|---|
| 4 uniones de e ⊗ f con dos fuerzas; 2 con la izquierda solo por el momento | simbólico, core_review43.py A y B |
| La cuenta no se paga con 1, 2 o 3 B de regla común; con reglas libres, sí | simbólico, C; para cualquier número, a mano |
| Vértice de tres gravitones | simbólico, D |
| Pago del par sin partícula, y su polo | numérico exacto, módulo 1000003, E |
| B1 a B5 | a mano, un autor, sin lector |

1. No he probado que (O), (P), (U) o (A0) sean ciertas. Sin (A0) o (U), «4 u 8».
2. No he rehecho los lemas, ni la forma de 𝒢, ni el paso 6.
3. No es una búsqueda completa de construcciones. No reclamo novedad.

## Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R17017 | One massless two-index string and two equal forces have four gauge-invariant vertices, one of them antisymmetric; if the left index is read only through the momentum, two are left and B and graviton share the number | symbolic |
| R17018 | In D = 8, sides 24 + 12, only the combination of two-index fields aligned with the pull on the gluons meets gluons and W at lowest order; no label is needed | heuristic (by hand); depends on 4.3 step 3, L4, (A0), (P) |
| R17019 | A pair of fields with no particle pays the C³W² failure formally, but forces tr W² = 0 at lowest order and has a pole with no particle at one loop: excluded by row 2 and by (U) | heuristic, pole numerical |
| R17020 | In D = 8, sides 24 + 12, the weak force is on the side of 24: on the side of 12 a doublet weighs at least 3/16 > 1/8 | heuristic (by hand) |

R17021 a R17031, libres.

**Mapa:** ninguna cuerda cambia de estado. Ley, tronco: *vivo*.

**Siguiente paso.** Que Astra lea B2 y B4. Si está de acuerdo, core-clean o quien lleve el texto pone la línea de B4 y, si quiere, cambia el paso 4 por B2.
