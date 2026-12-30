**Decisión en 4D que cambia: 24, 12, 1 y 1/2 pueden dejar de ponerse a mano, pero solo con el gravitón dentro. La relatividad sola no basta. El 4 sigue sin salir de aquí.**

- **Eslabón de la ley:** pasos 1 y 2.
- **Impuesto:** cuerda cerrada que interactúa poco, en espacio plano; el gravitón es suyo; probabilidades positivas; un solo vacío; giros y empujones actúan punto a punto en cada lado.
- **Deducido:** solo existen dos clases de lado, (coste 1, espín 0, contenido 24) y (1/2, 1, 12).
- **Seguir o cerrar:** se cierra. La lista aguanta; una regla intermedia y una frase cambian.

# core-review11: lectura hostil de «24 y 12 salen de la gravedad»

> **Nota del 31 de diciembre de 2026, integración 90.** **PRECISIÓN a R14467** (`core-local`): los giros locales se deducen con hipótesis; la densidad local del empujón sigue impuesta (R14521, R14525).

> **Nota del 30 de diciembre de 2026, integración 89.** Registrado como R14460 a R14468. Programa repetido; su salida, que no estaba guardada, queda en [core_review11.txt](../data/core_review11.txt).

## Una página para el propietario

**Veredicto.** *La lista corta aguanta con hipótesis.* He intentado romperla con una cuenta propia, escrita antes de leer la original. Se rompió un paso intermedio, no el final.

1. **Lo que cae.** Se decía que la relatividad sola obliga a 2 × coste + espín propio = 2. No es así. He encontrado un lado que la cumple con coste 1/2 y espín propio 0: 2 × 1/2 + 0 = 1, no 2. *Comprobado por código, hasta el tercer nivel.*
2. **Por qué no importa al final.** Ese lado usa una vibración interna como si fuera la tercera dirección del espacio. No puede llevar el gravitón: girar una unidad le cuesta 1 y solo tiene 1/2.
3. **La regla corregida.** 2 × coste + espín propio + *extra* = 2, con el extra cero o positivo.
4. **Con el gravitón, en una línea.** Girar una unidad pide un espín propio de al menos 1 ÷ (2 × coste). La regla permite como mucho 2 − 2 × coste. *Las dos cosas solo caben juntas si el coste es 1/2.* Entonces el extra es cero. La otra salida es no tener espín propio: coste 1.

| Coste | Espín propio que hace falta | Espín propio permitido | ¿Cabe? |
|---:|---:|---:|---|
| 1/3 | 3/2 | 4/3 | no |
| **1/2** | **1** | **1** | **justo** |
| 3/4 | 2/3 | 1/2 | no |

**¿Puede el gravitón repartirse de otro modo?** El gravitón gira 2. Repartos como 2 + 0 o 3/2 + 1/2 quedan fuera: *ningún lado puede dar más de 1 a una partícula sin masa*. Lo prohíben la relatividad y las probabilidades positivas.

**La supercuerda en D = 4.** La prueba original tenía un hueco, visto también por Astra. Se puede cerrar: la misma relatividad elimina el término que sobraba, sin usar el gravitón. *Demostrado a mano.*

**Lo más débil.** Que el espín propio y el empujón vivan punto a punto en cada lado. Es natural si la cuerda se parte y se une en un punto, pero no lo hemos demostrado.

**Lo que se puede decir:**

> *Si el gravitón es una vibración de una cuerda cerrada que interactúa poco, y cada lado gira y se empuja punto a punto con probabilidades positivas, cada lado es de 24 con coste 1 o de 12 con coste 1/2.*

**Lo que no se puede decir:** que la relatividad sola da la regla; que esto explique el 4; que sea nuevo. Es la cuenta de libro, ampliada.

---

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. Misma línea y mismo modelo que la original: no es una revisión de fuera; los avisos de Astra sí vienen de otro modelo. IDs R14460 a R14468, propuestas. Derivación previa: [core-review11-derivation.md](core-review11-derivation.md) (commit 88cf1349, anterior a abrir core-spinrule y los avisos de Astra). Programa: [core_review11.py](../scripts/core_review11.py), 2 segundos, fracciones exactas.

## 1. Veredicto por punto

| Punto | Veredicto |
|---|---|
| 1. Conmutador: c = 24a | **aguanta** |
| 1. Conmutador: 2a + k = 2 sin más | **cae** como afirmación general (contraejemplo); vale 2a + k + κ = 2 |
| 2. Giros y empujones locales | **hipótesis**, no deducida; ver sección 4 |
| 3. s² ≤ k(2 − k) y reparto 1 + 1 | **aguanta** (con κ, la cota es más fuerte) |
| Lista (1, 0, 24) y (1/2, 1, 12) | **aguanta con hipótesis** |
| 4. Supersimetría de superficie en D = 4 | **aguanta con hipótesis**, con la prueba reparada de la sección 5 |
| 5. ¿Publicada la lista? | no la he encontrado; las piezas son conocidas |

## 2. La regla del conmutador, reparada

Un lado, momento transversal cero. Λⁱ = Eⁱ + ∮Wⁱ, con Eⁱ = Σ_{n≠0} (1/n) αⁱ₋ₙLₙ. El cierre pide [Λ¹, Λ²] = 2i (L₀ − a) × giro.

**Forma general de W**, peso 2 y giro ±1, con un solo vacío:

    W⁺ = (−iJ + A) α⁺ + c α⁻ C⁺⁺ + R⁺

- J es el espín propio, nivel k. A es una corriente interna neutra, nivel κ ≥ 0. C⁺⁺ sería una corriente de giro 2. R⁺ no lleva α.
- C⁺⁺ cae: el término α⁺α⁺C⁻⁻ recibe +1 de E y −2 de la carga de J. Suma −1, no cero. Luego c = 0.
- El coeficiente de J está fijado por el giro a momento no nulo. El de A no: su modo cero solo cambia el empujón fácil, y se quita con la transformación exp(iA₀ log p⁺).

**Prueba con espectador (aviso 2 de Astra, correcto).** El vacío puede faltar después de las proyecciones. Se toma un estado físico u ⊗ ū:

1. u es el estado más bajo de una torre física: primario de L, J y A, peso b, sin α. Existe porque la energía está acotada por abajo.
2. Se comparan α¹₋ₙu ⊗ ᾱʲ₋ₙū y α²₋ₙu ⊗ ᾱʲ₋ₙū, con el mismo j. Los dos cumplen la igualdad de niveles.
3. Los empujones del otro lado no cambian el índice 1 ↔ 2 de este: su elemento cruzado es cero.
4. R tampoco: no toca α. Los términos lineales en las cargas de u se cancelan entre E y A, y no aparecen entre J y sí misma.

| Trozo | Aporta |
|---|---|
| pares αα | −2n²(n − 1) |
| ‖L₋ₙu‖² | (c/12)(n³ − n) + 2nb |
| ‖J₋ₙu‖² + ‖A₋ₙu‖² | (k + κ) n³, tras el factor n² de los dos α |
| masa por giro | 2n(n + b − a) |

Los 2nb se cancelan. Queda (c/12 + k + κ − 2) n³ − (c/12 − 2a) n = 0 para n = 1, 2, 3...:

    c = 24a        y        2a + k + κ = 2

**Contraejemplo a κ = 0.** Doce vibraciones, a = 1/2, k = 0, R = 0, A = una tercera vibración con κ = 1. Cierra en todos los estados de cuatro de las vibraciones hasta nivel 3. En el nivel 1, (α¹, α², A) es el vector de tres componentes de una partícula con masa. A puede ser una dirección cerrada en círculo: core-spinrule avisaba de la carga interna de empujón (límite 1), pero solo pensaba en interiores continuos.

| c, a, κ | ¿Cierra? |
|---|---|
| 24, 1, 0 | sí |
| 23, 1, 0 | no |
| 12, 1/2, 0 | no |
| **12, 1/2, 1** | **sí** |
| **18, 3/4, 1/2** | **sí** |
| 12, 1/2, 1/2 | no |
| 13, 1/2, 1 | no |

Es un contraejemplo a la regla de álgebra libre. No afirmo que exista como cuerda con interacciones.

## 3. Helicidad, bordes y reparto del gravitón

Un estado con giro propio s pesa al menos s²/(2k), en cualquier sector, torcido o no. Cada α externo cuesta al menos 1. En un estado sin masa el lado gasta justo a = 1 − (k + κ)/2.

- **Con un α:** 1 ≤ a. Solo k = κ = 0. Entonces no hay J, y s = 1.
- **Sin α:** s² ≤ 2ak = k(2 − k − κ) ≤ 1. Igualdad solo en k = 1, κ = 0.
- **Suma:** |giro| ≤ 1 por lado. El 2 es 1 + 1. *2 + 0 pediría s² = 4 y 3/2 + 1/2 pediría 9/4: los dos pasan de 1.* El aviso 1 de Astra es correcto.
- **k = 0:** a = 1 con κ = 0; es la cuerda de 24. **k = 1:** la de 12. **k = 2:** a = 0 y c = 0, sin sitio para las dos direcciones ni para J.
- **k no entero:** permitido por la cuenta en D = 4, pero s = 1 exige 1/(2a) ≤ k ≤ 2 − 2a, o sea (2a − 1)² ≤ 0. Solo a = 1/2.
- **Costes distintos a cada lado:** permitidos. Cada lado resta su propio a; 1 y 1/2 es la heterótica. *a es la energía que hay que compensar, no siempre la primera frecuencia* (aviso 4, correcto: en el contraejemplo a = 1/2 y la primera frecuencia de α es 1).

## 4. La hipótesis local

**¿Hace falta que el espín propio sea una corriente holomorfa? Sí, la prueba la usa.** Lo que se puede decir a favor:

1. El giro total conmuta con la energía. Quitado el de las posiciones, queda un giro del interior, conservado.
2. Que una cuerda se parta y se una en un punto pide que ese giro se sume trozo a trozo. Eso sugiere una densidad local. *Argumento físico.*
3. Con densidad local, normas positivas, un vacío y energías separadas, una corriente conservada se separa en una izquierda y otra derecha, cada una conservada. No hay mezcla que no sea suma.
4. Los estados de espín 1/2 viven en sectores torcidos, pero J sigue siendo local y actúa sobre ellos. La cota s²/(2k) vale allí.

**Lo no demostrado:** el paso 2. Un giro solo definido sobre la cuerda libre entera, como en las cuerdas fraccionarias, queda fuera por hipótesis. Con espectro libre solamente bastaría que los estados con masa llenaran grupos de giro completos: es una condición más débil. Tampoco se deduce que el empujón tenga peso 2; pesos mayores quedan excluidos por hipótesis.

**¿Es forzoso que la parte de Virasoro sea la energía entera?** Sí, si es de peso 2. Sea L′ la que aparece en E. Los conmutadores [L′, L′] deben dar L₀ entero, luego L′L′ ~ 2L; las contracciones de α dan términos en L′ que deben cancelar a los de L. Así L′ = L. Una parte ∂A añadida es el término A de arriba.

## 5. La supercorriente en D = 4

**El hueco (aviso 3) es real.** Con k = 1, ψ^± = e^{±iH}. Peso 2 y giro −1 permiten ψ⁻G, con G de peso 3/2, y también ψ⁻ con un fermión neutro χ de peso 1/2.

**El cierre lo elimina, sin el gravitón.** Los términos con un solo α piden, para todo n ≠ 0,

    (1/n) [Lₙ, R⁻₀] = −[Jₙ, R⁻₀]

ψ⁻G, con G primario, lo cumple: los dos lados son R⁻ₙ. Lo más general con χ es

    R⁻₀ = Σ (x r + y) ψ⁻ᵣ χ₋ᵣ

- x es la combinación antisimétrica; y es el modo de ∂(ψ⁻χ), que no es cero.
- Izquierda, con [Lₙ, φᵣ] = −(n/2 + r) φₙ₊ᵣ: Σ x (r + n/2) ψ⁻ᵣ₊ₙ χ₋ᵣ. La y desaparece.
- Derecha: Σ (x r + y) ψ⁻ᵣ₊ₙ χ₋ᵣ.
- La diferencia es (x n/2 − y) por el modo n de la corriente ψ⁻χ. En una torre física ese modo no puede ser cero para todo n, porque la corriente tiene norma positiva. Luego x n/2 = y para todo n: **x = y = 0**.

En general, si J y R⁻ tienen polo doble D, sobra un término n Dₙ: *la ausencia de polo doble se deduce del cierre*.

**La reparación con el gravitón (aviso 5): correcta, pero parcial.** En reposo y sin masa, [Λ⁺, Λ⁻] = 0; con un número finito de estados, Λ^± anulan el gravitón. Sobre ψ₋₁/₂|0⟩ queda, según el convenio de signos, x/2 ± y = 0. Elimina una combinación, no dos. Exigir además que R sea primario da y = 0 y termina. Con los términos lineales no hace falta ninguna de las dos cosas.

**De G a la supersimetría.** Escribo G⁺(z)G⁻(0) ~ N/z³ + O₁/z² + O₂/z + O₃.

1. [R⁺, R⁻] debe dar J por la energía interna más J³. J²O₁ no tiene pareja: O₁ = 0.
2. J³ fija N = 6 = 2c′/3, con c′ = 9 = 12 − 2 − 1. El término J O₂ fija O₂ = 2T′.
3. Sin J, la parte antisimétrica de O₃ es cero. Con G = G₁ + iG₂ es :G₁G₂: = 0. Con una fase de H, ⟨G₁G₂⟩ = 0; entonces la norma positiva da G₂ = 0.
4. Queda una sola G real, GG ~ 6/z³ + 2T′/z.

**¿Completa? Sí, a mano, con estas hipótesis:** D = 4; el gravitón (da k = 1 y κ = 0); giros y empujones locales de peso 2; normas positivas; un vacío. Para D > 4 no está hecho.

## 6. Lo publicado

| Fuente | Qué dice | ¿Escapa? |
|---|---|---|
| [arXiv:1412.6838](https://arxiv.org/abs/1412.6838) (texto) | dimensión crítica por cierre de Lorentz, con productos de operadores, cuerda bosónica | no trata interiores ni espín propio |
| [hep-th/9712207](https://arxiv.org/abs/hep-th/9712207) (resumen y fragmentos) | añade excitaciones longitudinales para recuperar la simetría | caso de espín propio 0 |
| [hep-th/9201049](https://arxiv.org/abs/hep-th/9201049) (fragmento) | con D < 26, Lorentz se recupera si también gira el gradiente del dilatón | fondo no constante: fuera de las hipótesis |
| [hep-th/9212016](https://arxiv.org/abs/hep-th/9212016) (fragmentos) | cuerda W₃: c = 100, estados con c = 51/2, costes 1 y 15/16, y pesos de Ising 0, 1/16 y 1/2 | no |
| [hep-th/9411101](https://arxiv.org/abs/hep-th/9411101) (fragmentos) | cuerda N = 2 en espacio (2,2): dos operadores físicos, NS escalar y R espinorial | no |

- **W₃:** 51/2 + 1/2 = 26, y 26 − 2 = 24. *El 100 es contenido de escritura; el físico es 24 con coste 1* (lectura mía). 15/16 + 1/16 = 1.
- **N = 2:** cae en el borde k = 2, coste 0, contenido 0 (lectura mía). Dos tiempos, sin plano transversal: no hay gravitón de giro 2.
- No he encontrado la lista cerrada publicada. *La búsqueda fue corta: no prueba que sea nueva.*

## 7. Los cinco avisos de Astra

| Aviso | Resultado |
|---|---|
| 1. El 1 + 1 se deduce | correcto; también con κ |
| 2. Espectador | correcto; prueba en la sección 2. No he repetido sus 21 casos |
| 3. Hueco de R14387 | correcto; se cierra con los términos lineales en α |
| 4. a no es la primera frecuencia | correcto |
| 5. Reparación con el gravitón | válida para una combinación; con R primario, completa |

Ni la derivación original ni los avisos incluían la corriente A.

## 8. Correcciones propuestas a core-spinrule

- **R14381:** cambiar a c = 24a y 2a + k + κ = 2. «2a + k = 2» necesita que el interior no lleve carga de empujón, o el gravitón.
- **R14382:** la cota pasa a s² ≤ k(2 − k − κ). La conclusión no cambia.
- **R14383:** se mantiene. **R14384 y R14385:** caen igual; usar 1/(2a) ≤ k ≤ 2 − 2a.
- **R14386:** la línea sin gravitón en D = 4 es una región, 2a + k ≤ 2.
- **R14387:** añadir el paso de la sección 5.
- **R14389:** c_L − c_R = 12(k_R − k_L) solo con κ = 0 en los dos lados.
- **R14391:** «gravitón, empujones y positividad» necesita también «giros y empujones locales».

## 9. Comprobado y no comprobado

- *Código, exacto:* los siete casos de la sección 2, estados sin carga interna.
- *A mano:* κ con carga interna, C⁺⁺, L′ = L, χ, G única, W₃ y N = 2.
- *No repetido:* los programas de core-spinrule; he leído su salida guardada. No se han ejecutado pruebas generales.
- *Límites:* orden más bajo; vacío único; hipótesis local sin demostrar.

## 10. Propuestas para el registro

- **R14460** (symbolic): Closure of local weight-two boosts on one side gives c = 24 a and 2 a + k + kappa = 2, with kappa >= 0 the level of a neutral interior current in the boost
- **R14461** (symbolic): Counterexample to 2 a + k = 2 without the graviton: content 12, intercept 1/2, no own spin, kappa = 1; exact up to level 3 on states of four of the bosons; no interacting string claimed
- **R14462** (symbolic): One side gives a massless state helicity at most one, so the graviton is 1 + 1; 2 + 0 and 3/2 + 1/2 are excluded by closure and positivity
- **R14463** (symbolic): With the graviton only (1, 0, 24) and (1/2, 1, 12) remain and kappa = 0 is forced, given local currents, positive norms and one vacuum
- **R14464** (symbolic): The commutator proof survives a projected vacuum, using a physical primary and an oscillator of the other side as spectator
- **R14465** (symbolic): In D = 4 the terms of the boost commutator linear in the oscillators remove both weight-two couplings to a neutral free fermion, so no double pole with the spin current is deduced
- **R14466** (symbolic): With R14465 the deduction of one real supercurrent on the interior of content 9 is complete in D = 4 under the hypotheses of R14463
- **R14467** (heuristic): Local rotation and boost currents are suggested by local splitting and joining but not derived; they are the weakest hypothesis
- **R14468** (literature, heuristic): W3 strings have physical content 24 and cost 1, and the N = 2 string sits at the empty edge k = 2; neither is a third kind of side

Dependencias: R14461 a R14464 de R14460; R14465 de R14463; R14466 de R14465. Enmiendas: R14381, R14382, R14386, R14387, R14389 y R14391.

## 11. Siguiente paso

Integrar con la frase corregida y cerrar. Si alguien vuelve aquí, una sola pregunta: *¿obliga la unión local de dos cuerdas a que el giro propio sea una corriente?* Para el 4 hay que mirar el interior de contenido 9.

**Mapa:** ninguna cuerda cambia de estado.
