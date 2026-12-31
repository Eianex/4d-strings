**A SE TIENE CON CUATRO ARREGLOS PEQUEÑOS; B SE TIENE, CON UNA FILA DE LA TABLA MAL ESCRITA Y UNA LÍNEA QUE AÑADIR. NO CAE NADA, Y LA CUENTA NO CAMBIA: 11 FILAS, 8 SUPOSICIONES, 30 FRASES.** *A mano, un lector del mismo modelo que los autores; el control de B en una cuerda girada, por programa exacto.*

> **Nota del 31 de diciembre de 2026, integración 103.** Registrado como R16738 a R16743. Sus arreglos están en core-final @ a84e41ce y en la octava edición de [core-law](core-law.md).

- **Eslabón de la ley:** las suposiciones (W) y (O), de las que cuelgan 24, 12, 26, 10 y «no 8». **Decisión en 4D que cambia:** la próxima corrección de la séptima edición puede tomar (W₀).
- **Impuesto:** las demás filas y suposiciones, con las palabras de core-final @ 6215f48f.
- **Deducido:** que la pareja con logaritmo hereda lo que usa el paso C; que no hay círculo; que «igual energía» llega a cada modo que usa el Lema 6.
- **Seguir o cerrar:** se cierra. Falta que core-final aplique la sección 4, y que lo lea otro modelo.

# core-review38: lectura hostil de (W₀) y de las palabras nuevas de (O)

## Media página, por pasos

1. **La primera pregunta.** Al estirar la cuerda, ¿cambia su densidad de energía por un número limpio, o puede llevar además un logaritmo? core-weigh dice que el logaritmo se excluye solo, si la densidad se mezcla con unos pocos campos.
2. **El peligro.** Que para probarlo se usara ya lo que se quiere probar. *No pasa.* El último compañero del logaritmo tiene talla limpia sin suponerlo, y con él basta.
3. **Por qué se excluye.** Ese compañero corre en un solo sentido. Entonces solo choca con la energía en un punto. Un logaritmo haría que chocara también lejos.
4. **La segunda pregunta.** (O) ahora habla solo de cuerdas que vuelan con la misma energía antes y después. ¿Basta para el Lema 6, que usa los giros de *todos* los niveles?
5. **Sí.** Si un giro interior baja n escalones, un temblor de la cuerda sube n. La suma no cambia, así que se ve en vuelo. *Vale para cada n.* En una cuerda girada los escalones empiezan en un tercio, pero se siguen subiendo de uno en uno.
6. **Lo que no se ve nunca** son saltos interiores de un tercio de escalón. Ningún temblor los compensa, y la prueba no los usa.

*Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R16738 a R16743, propuestas. Leídos: core-weigh @ 553d0fbd, core-final @ 6215f48f, core-review37 @ 97fc2148. Programa: [core_review38.py](../scripts/core_review38.py).*

## 1. Veredicto por línea

| Línea | Veredicto |
|---|---|
| A 3.1, presión = energía sin tallas | **se tiene, con arreglo A1** (va antes del paso A) |
| A 3.2, solo cuenta la talla 2 | **se tiene** |
| A 3.3 paso 1, lo que hereda el trío | **se tiene, con arreglo A2** |
| A 3.3 pasos 2 a 4, sin logaritmos | **se tiene**; rehecho por mi cuenta |
| A 3.4, ninguna familia finita lleva logaritmos | **se tiene**; no lo usa el Lema 2 |
| A sección 1, «estrictamente dentro de (W)» | **se tiene con arreglo A3**: depende de cómo se lea (W) |
| A sección 6, «continuous by (W₀) and (O)» | **se tiene, con arreglo A4** |
| B, palabras exactas de (O) | **se tienen** |
| B, tabla: L2 F, L4, 𝒢, L5, L7, L8, 4.3, adjuntos | **se tienen** |
| B, tabla: L6 | **el uso se tiene; la fila está mal escrita**, arreglo B1 |
| B, tabla: 4.2 | **se tiene, con arreglo B2** |
| B, «cero en todos sus modos enteros» | **se tiene**, también para S, U, R y N |

## 2. A: el logaritmo

**2.1 Mi argumento, hecho antes de comparar.** Sea n la parte nilpotente de δ en la talla 2, y m ≥ 1 la última potencia que no anula a h y g a la vez. Sea θ = (h + g)/2, y T′ = nᵐθ.
1. n T′ = 0: T′ tiene talla 2 exacta. *No se supone: es el último de la fila.*
2. Si T′ depende solo de u = σ − t, el conmutador de T′(u) con θ(0) es cero para u ≠ 0, porque se puede mirar en t = 0. Es una suma finita de derivadas de δ(u). Su parte de energía positiva es un polinomio en ω.
3. La calma no cambia al estirar. Luego los espectros μₖ de T′ con nᵏθ cumplen una cadena, y μ₀ = ω³ × (polinomio en ln ω), con (−1)ᵐ c′/m! delante de (ln ω)ᵐ, y c′ω³ el espectro de T′ consigo mismo.
4. ω³ ln ω, ω³ (ln ω)², … y las potencias de ω son independientes. Luego c′ = 0, T′|0⟩ = 0, y por B, T′ = 0. Lo mismo con θ̄ = (h − g)/2. Entonces nᵐh = nᵐg = 0: contradicción. ∎

Coincide con el suyo, salvo un signo que no importa. *Control de que las normas hacen falta:* en las teorías con logaritmos conocidas, T tiene un compañero y norma cero. Allí c′ = 0 y no hay contradicción. Lo que las echa es el paso B, que viene de (S′).

**2.2 ¿Qué hereda el trío nᵐ(h, j, g)?**

| Lo que usa «Only r = ±1» | ¿Se hereda? |
|---|---|
| las dos leyes | sí: estirar lleva cada ley en sí misma, y n es un polinomio en δ |
| el cono, también con h, j, g sin tocar | sí: son sumas finitas de campos locales de la misma familia |
| campos hermíticos | sí: δ es real y su valor propio aquí es 2 |
| normas positivas y H ≥ \|P\| | sí: hablan del espacio y de H y P, no de qué campo se mira |
| ρ_h = ω²f(r) | sí: talla 2 exacta y calma que no cambia al estirar |
| ρ_j = f/r² finita en r = 0 | sí: nᵐj es un campo, y su función de dos puntos existe |
| el campo V | **no se usa:** hizo su trabajo antes, en 3.1 |
| que ∫nᵐh sea la energía | **no se usa.** De hecho ∫nᵐh no mueve nada |
| paso B | sí: nᵐh es una combinación de los h estirados |

**2.3 El orden, sin círculo.** 3.1 (leyes y V) → A → B → 3.2 (talla 2, con posible logaritmo) → C para el trío, que ya tiene talla exacta → 3.3 → C para h, j, g → D, E, F. El paso C se usa dos veces, con dos tríos distintos. A y B no piden talla: piden que ω_ℓ(O) sea continua en ℓ, y con una familia finita lo es, con logaritmos o sin ellos. 3.4 usa T y D, y va al final.

**2.4 Los arreglos.**
- **A1, el sitio de 3.1.** La sección 6 de core-weigh deja el cambio de densidades dentro de C. Pero el paso B ya necesita la familia finita, y (W₀) solo la da para las densidades *cambiadas*. V y las originales pueden mezclarse con infinitos campos. *Arreglo:* hacer el cambio antes de A, y definir 𝒜(I) con las densidades cambiadas. A no pierde nada: H es la misma. El cambio solo usa leyes locales y V. **V no necesita talla, ni familia finita;** solo ser local.
- **A2, j sin apoyo.** core-weigh toma nᵐ sobre los tres campos. Podría quedar nᵐj ≠ 0 con nᵐh = nᵐg = 0, y entonces T′ = 0 no contradice nada. *Arreglo:* definir m con h y g solos. T no usa j. (Además ese j no existiría: las leyes darían un campo igual en todo σ y en todo t, un número con talla 2.)
- **A3, «finitos».** Si (W) se lee «cada campo es suma *finita* de campos con talla», (W₀) está estrictamente dentro. Si admite sumas infinitas, no: su propio ejemplo Σ e^(−n⁴) cos(nY/R) cumpliría (W), y una densidad así rompería (W₀). *«Finitos» no está escrito en (W), pero el paso C ya lo gastaba:* «split everything by total weight» solo da campos locales si la suma es finita; con infinitas, la pieza de talla 2 es un límite, y B no vale para límites. *Arreglo:* decir «inside (W) as step C used it». No es una frase nueva en la cuenta; quien lea (W) con sumas infinitas debe verla como contenido.
- **A4, continuidad.** Que un estiramiento actúe con matrices finitas no lo hace continuo por sí solo. Lo es porque lo genera una densidad (fila 11). Bastan esas palabras.

**2.5 Compatible con core-review37.** Su arreglo de F mueve K y K† con el estiramiento *izquierdo*, y pide que sea diagonal. (W₀) no da eso: solo habla de h, j y g. Tampoco lo daba el texto de 6215f48f, que ya usaba una sola talla total. Queda a cargo del pase de F, no de (W₀).

## 3. B: la tabla de usos

**3.1 La regla que lo decide todo.** En vuelo, la energía izquierda no cambia, y la derecha tampoco. Un campo del interior que baja la izquierda en ν necesita algo que la suba en ν. Solo pueden hacerlo los α y los Lₙ, que mueven números enteros. Luego:
- ν entero: *siempre* se lee, para cualquier n, con α₋ₙ. L1 asegura que el estado está en la lista.
- ν no entero: no se lee nunca, ni a orden ε⁰, ni a orden ε, ni en la segunda vuelta del cambio de coordinadas, porque la unión contiene *un solo* modo del campo cada vez.

**3.2 El Lema 6 y los giros de todos los niveles.** El generador lleva α₋ₙSₙ y S₋ₙαₙ, para todo n > 0. Los dos dejan igual la energía. Luego cada Sₙ y cada Uₙ con n ≠ 0 se lee en vuelo, y S₀ también. R solo entra por su modo cero. *El álgebra de los S no se lee de V:* es la de los campos, por L2 F. En L7, los estados del medio de Q¹Q² tienen la misma M, a cada lado. Primero ε → 0 a niveles fijos, y después n grande: el orden que pide (O).

**3.3 ¿Hace falta alguna vez un salto no entero?**

| Pieza | Por qué no |
|---|---|
| S, U, J | talla (1, 0): dejan quieto el otro lado. Si los dos estados están en la lista, el salto es entero (L1) |
| R | en el generador solo está R₀ |
| N, «un número» | sale de talla (0, 0) y de L2 D con (J), no de comparar interiores |
| K mixtos en L4 | E1 a E3 usan solo modos enteros; los otros quedan sin leer |
| Φ de talla (1, 1), en L6 paso 4 | entra en 𝒢 como Φ₋ₙ,₀: entero |

**3.4 Control exacto en una cuerda girada.** *Por programa, a primer orden en ε, con fracciones.* Una cuerda larga con giro 0, 1/3, 2/3, 1/6 o 1/2 se une a una corta. La corta quita un temblor r del interior y pone r₁. Un temblor m de X pasa a m₁, con r + m = r₁ + m₁.
- *Si r₁ = r:* la corrección de orden ε, relativa, es la misma para todos los r, enteros o no. Es el número común de (O).
- *Si r₁ = r + j:* el elemento es ε·r·m/j, exactamente lo que da 𝒢. Coincide en todos los casos.

Prueba un campo de talla (2, 0) hecho de osciladores libres, no la cuerda entera ni el lado de 12 con fermiones.

**3.5 Los arreglos.**
- **B1, la fila de L6.** Dice *«elements at p_⊥ = 0, L₀ = a on both sides»*. Para una cuerda con masa eso es falso: en p_⊥ = 0, L₀ − a = M²/4. Lo que se lee en vuelo tiene p_⊥² = −M², y ahí L₀ = a. *Después* se lleva a p_⊥ = 0, porque los campos no dependen de p. **Texto:** "elements in flight, p_⊥² = −M², L₀ = a; the operator found, made of fields, is then used at p_⊥ = 0, between equal M". L7 ya usa el valor correcto.
- **B2, la fila de 4.2.** En vuelo solo se ve J₀ᵃ. De ahí no sale que Jᵃₙ, con n ≠ 0, gire como un octeto: podría llevar sumada una corriente N′ con N′₀ = 0, que nadie ve. *Arreglo:* las corrientes de talla 1 que los Qᵃ generan forman un espacio finito, con norma positiva que Qᵃ respeta. Las de carga cero en todas partes forman una parte que Qᵃ respeta también. Se quita esa parte: J₀ᵃ no cambia, y lo que queda es un octeto en todos sus modos. **Texto:** "take off from Jᵃ its part without charge, orthogonal in the level; J₀ᵃ is the same". L6 ya dice algo parecido de S. *4.3, paso 3, no lo necesita:* allí se lee la entrada entera, en vuelo.

*No es urgente:* ninguno de los dos cambia un resultado de la integración 102.

## 4. Qué poner en core-final

1. **Fila 11:** (W₀) en lugar de (W), con sus palabras exactas y "The stretch acts continuously, for a density makes it."
2. **L2, «Fields»:** "the improved densities of the remainder (pressure = energy, by V)". El cambio va ahí, antes de A.
3. **L2 C:** 3.2; 3.3 con m definido por h y g; luego «Only r = ±1».
4. **Sección 5:** B1 y B2 en la tabla; "inside (W) as step C used it".
5. Lo demás de la sección 6 de core-weigh, igual.

## 5. Límites

1. Mismo modelo que los autores, a mano, rigor de físico. Que coincidamos vale menos que si coincidiera otro modelo.
2. No he buscado un ejemplo que rompa solo (W₀), ni rehecho entera la lista de campos de L4 y L6. No juzgo (J), (S′) ni si las suposiciones son ciertas.
3. Lo que sigue supuesto en A es lo que dice su autor: que las densidades no escondan una franja continua de tallas.
4. Ejecutado: core_review38.py y ruff. Ni pytest ni Lean. No he vuelto a ejecutar core_weigh.py ni core_final_o.py.

## 6. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R16738 | VERDICT: a hostile reader of the same model finds that (W0) of core-weigh can replace (W) in Lemma 2 with four small repairs, and that (O) at equal energy is enough for every listed use, with one row reworded and one line added in 4.2; count unchanged | heuristic, by hand; supports R16710 and R16489 |
| R16739 | The top logarithmic partners of h and g inherit laws, cone, hermiticity, spectrum condition and exact weight 2, and need neither V nor the energy as their integral; step C is used on them before it is used on the densities, so there is no circle | symbolic, by hand; supports R16712 |
| R16740 | The improvement must come before step A, with the algebra of a piece made from the improved densities, because (W0) says nothing of V or of the original densities | symbolic, by hand; amends R16710 |
| R16741 | (W0) lies strictly inside (W) only if (W) means finite sums of fields of definite weight, which is how step C already used it | bookkeeping, by reading; amends R16710 |
| R16742 | At equal energy every whole mode of the own-turn and phase currents is read, balanced by one oscillator, and jumps that are not whole never enter at any order; on a string turned by 0, 1/3, 2/3, 1/6 or 1/2 the first-order elements agree exactly with the change of coordinates | symbolic, by hand; exact for free oscillators, one side, core_review38.py; supports R16489, R16730 |
| R16743 | In 4.2 the flight fixes only the zero modes of the colour currents; taking off their part without charge, orthogonal in the level, makes them an octet in all modes | symbolic, by hand; amends R16489 |

**Dependencias:** R16738 de R16739 a R16743; R16739 de R16712; R16740 y R16741 de R16710; R16742 de R16489 y R16730; R16743 de R16489. Libres: R16744 a R16757.

**Mapa:** ninguna cuerda cambia de estado. Ley, tronco: *vivo*.

## 7. Siguiente paso

Que core-final aplique la sección 4 junto con los textos de core-review37. Después, que otro modelo lea el Lema 2 entero, con esta pregunta: *¿sigue siendo finita la familia de h, j y g si la densidad que se elige al principio es otra?*
