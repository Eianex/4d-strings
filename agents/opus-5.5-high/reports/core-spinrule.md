**Decisión en 4D que cambia: «un lado lleva pareja de espín y el otro no» y «la supercuerda» dejan de ser frases puestas a mano. Salen de tres cosas: hay gravedad, valen los giros y empujones de la relatividad, y las probabilidades son positivas. El 4 no sale de aquí.**

- **Eslabón de la ley:** pasos 1 y 2. ¿Vienen el 24, el 12, el 1 y el 1/2 de un solo hecho, que existe la gravedad?
- **Impuesto:** una cuerda cerrada que interactúa poco, en espacio plano; el gravitón es uno de sus estados; giros y empujones actúan punto a punto sobre la cuerda; probabilidades positivas.
- **Deducido:** cada lado cumple 2 × coste + espín propio = 2 y contenido = 24 × coste. Con el gravitón quedan solo dos lados: (coste 1, espín 0, contenido 24) y (1/2, 1, 12). Las soluciones raras caen todas.
- **Seguir o cerrar: esta pregunta se cierra con un sí.** La lista es la corta. No dice nada del tercer paso ni elige D = 4.

# core-spinrule: 24, 12, 1 y 1/2 a partir de la gravedad

> **Nota del 30 de diciembre de 2026, integración 89.** Registrado como R14380 a R14391, **con las correcciones de `core-review11`** (R14460 a R14468). (1) «2 × coste + espín propio = 2» no sale de la relatividad sola: la regla es 2a + k + κ = 2, y el gravitón obliga a κ = 0. (2) La cota es s² ≤ k (2 − k − κ). (3) Sin gravitón, en D = 4 queda una región, 2a + k ≤ 2, no una línea. (4) La sección 5 tenía un hueco, visto por Astra, cerrado en R14465 y R14466. (5) c_L − c_R = 12 (k_R − k_L) vale con κ = 0 en los dos lados. (6) Al veredicto le falta decir «giros y empujones locales». La lista de dos lados se mantiene.

## Una página para el propietario

**La pregunta.** Hasta ahora poníamos a mano que un lado de la cuerda lleva pareja de espín y el otro no. ¿Hace falta?

**Tres palabras.** El *coste* es lo que gasta la primera vibración. El *contenido* es cuántas vibraciones hay: 1 por cada posición, 1/2 por cada pareja de espín. El *espín propio* es el giro que un lado lleva encima, aparte de moverse en círculo.

**Paso a paso.**

1. **Empujar y girar tienen que encajar.** En relatividad, dos empujones seguidos en direcciones distintas dejan un giro. Una cuerda solo lo cumple si sus números cuadran.
2. **Se prueba con la vibración más sencilla.** Al empujarla se convierte en espín propio. Lo que aparece tiene que igualar a su masa. Sale una regla para cada lado:
   **2 × coste + espín propio = 2.**
3. **Se prueba con la segunda vibración.** Sale otra regla: **contenido = 24 × coste.** *Aquí nace el 24.*
4. **Entra la gravedad.** El gravitón gira 2: una unidad por cada lado. Una unidad de espín propio cuesta al menos 1 ÷ (2 × espín propio).
5. **Solo quedan dos lados:**

| Lado | coste | espín propio | contenido | direcciones |
|---|---:|---:|---:|---|
| sin pareja de espín | 1 | 0 | 24 × 1 = **24** | 24 + 2 = **26** como tope |
| con pareja de espín | 1/2 | 1 | 24 × 1/2 = **12** | 12 ÷ (1 + 1/2) = 8, y 8 + 2 = **10** como tope |

**Un ejemplo que cae.** Coste 1/6: contenido 24 × 1/6 = 4 y espín propio 2 − 2/6 = 5/3. Girar una unidad costaría al menos 3/10, y solo hay 1/6. *No llega.* Con 1/3 pasa lo mismo: hacen falta 3/8.

**Lo que se gana.**

- Cada lado se decide por su cuenta. Las tres cuerdas posibles son 24 y 24, 24 y 12, 12 y 12.
- El electrón gira 1/2: hace falta al menos un lado de 12.
- Nuestros quarks no caben con dos lados de 12 (conocido desde 1987). Queda **24 y 12**, la nuestra.
- En cuatro dimensiones, la simetría de superficie que define la supercuerda también sale sola.
- Ningún lado puede dar más de una unidad de giro a una partícula sin masa. *El gravitón llega al máximo: 1 + 1 = 2.*

**Lo que no se gana.** El 4 no sale. De hecho, sin gravitón D = 4 está *menos* atado que 6 o más dimensiones: queda una línea entera de soluciones. Y el tercer paso no entra: el 1/6 no es el coste de ningún giro.

**Confianza.** *El 26 y el 10 así deducidos son de libro. Los he ampliado a cualquier espín propio: demostrado a mano, con cuentas exactas de apoyo. Un autor, sin revisar. No he encontrado esta forma general publicada, y no digo que sea nueva.*

---

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R14380 a R14391, solo propuestas. Programa: [core_spinrule.py](../scripts/core_spinrule.py), 21 segundos, fracciones exactas. Salida: [core_spinrule.txt](../data/core_spinrule.txt).

## 1. Lo que ya estaba resuelto

- **De libro.** En la escritura con solo vibraciones físicas, el conmutador de dos empujones se anula solo con D = 26 y coste 1. Con parejas de espín, solo con D = 10 y coste 1/2.
- **Con un interior.** [hep-th/9712207](https://arxiv.org/abs/hep-th/9712207) añade excitaciones longitudinales para recuperar la simetría con D < 26. Es el caso de espín propio 0.
- **Fraccionarias.** [hep-th/9109001](https://arxiv.org/abs/hep-th/9109001) propuso D = 2 + 16/K. *Qué fue de ellas:* [hep-th/9311021](https://arxiv.org/abs/hep-th/9311021), nota b, dice que K = 4 admite como mucho cuatro dimensiones con la simetría completa y K = 8 como mucho tres. [hep-th/9305094](https://arxiv.org/abs/hep-th/9305094) deja abierta la construcción de una superficie con los giros completos. Ya estaba en R12011.
- **Espín máximo.** [arXiv:0804.4672](https://arxiv.org/abs/0804.4672) (resumen) prueba, sin cuerdas, que lo que siente la gravedad y no tiene masa gira como mucho 2.
- **Nuestro.** core-seen24 (R14323) daba (k − 1)² ≤ 0 suponiendo que un lado no lleva espín. core-hyp (parte 131) ya daba «como mucho un juego de parejas por lado».

## 2. La regla (R14380, R14381)

**Notación de un lado.** a = energía que hay que compensar (el coste del estado sin masa); c = contenido; k = nivel del espín propio, con ⟨S¹²₋ₙ|S¹²₋ₙ⟩ = k n. Momento transversal cero.

**El empujón.** En reposo, el que lleva i hacia la dirección longitudinal es

    Aⁱ = Σ (1/m) (αⁱ₋ₘ Lₘ − L₋ₘ αⁱₘ)  +  Λⁱ

- El primer término viene de despejar la coordenada longitudinal. L cuenta todo el contenido.
- Λⁱ es la parte propia, de peso 2. A momento p añade W⁽ⁱʲ⁾pʲ. El conmutador con el empujón fácil, [Jⁱ⁻, Jʲ⁺] = δⁱʲ J⁺⁻ − Jⁱʲ, obliga a que W sea el generador de giro propio.
- Luego Λⁱ = Sⁱʲ ∂Xʲ + Rⁱ, donde Rⁱ no contiene X.

**Qué se exige.** [A¹, A²] = −2 (N − a) J¹²: dos empujones dan un giro por la masa al cuadrado.

**La prueba.** Se aplica a αⁱ₋ₙ|0⟩. Rⁱ no contribuye: su modo cero anula el vacío. Quedan tres trozos ortogonales:

| Trozo | Aporta |
|---|---|
| pares αα | −2n²(n − 1) |
| L₋ₙ con sí mismo | (c/12)(n³ − n) |
| S₋ₙ con sí mismo | k n³ |

La suma tiene que ser 2n(n − a) para todo n:

    (c/12 + k − 2) n³ + 2n² − (c/12) n = 2n² − 2an

- Término n³: **c/12 + k = 2.**
- Término n: **c = 24a.**
- Juntas: **2a + k = 2.** Con n = 1 sale esta última directamente: k = 2(1 − a).

**No usa D, ni que k sea entero, ni supersimetría.** Solo pide dos direcciones transversales. En D = 3 no hay ninguna condición.

**Cada lado por separado.** Los empujones izquierdos no tocan el lado derecho. Los dos lados solo comparten la masa.

**Coincide con el axión.** Restando los dos lados: c_L − c_R = 12 (k_R − k_L). *La relación que core-seen24 leía desde fuera es la resta de dos reglas más fuertes.*

## 3. Todas las soluciones (R14382 a R14385)

**La desigualdad.** Un estado con giro propio s cuesta al menos s²/(2k), en cualquier sector. Con a = 1 − k/2:

    s² ≤ 2ak = k(2 − k) = 1 − (k − 1)²

1. **|s| ≤ 1** si 0 < k. Si k = 0, S = 0, y solo gira la vibración de una posición: cuesta 1 y da s = 1. Con k > 0 esa vibración no sirve, porque a < 1.
2. Luego una partícula sin masa gira como mucho 1 + 1 = 2.
3. El gravitón gira 2: cada lado da exactamente 1. No hay reparto 2 + 0.
4. **s = 1 exige k = 1, o k = 0.** No hay más.

| Caso raro | Lo que dice la regla | Coste mínimo de girar 1 | Veredicto |
|---|---|---|---|
| c = 18 con k = 1 | con c = 18, k = 1/2; con k = 1, c = 12 | – | contradice la regla |
| c = 6 con k = 2 | con c = 6, k = 3/2; con k = 2, c = 0 | – | contradice la regla |
| c = 18, k = 1/2, a = 3/4 | cumple | 1 | cae: 3/4 < 1 |
| c = 6, k = 3/2, a = 1/4 | cumple | 1/3 | cae: 1/4 < 1/3 |
| a = 1/3: c = 8, k = 4/3 | cumple | 3/8 | cae |
| a = 1/6: c = 4, k = 5/3 | cumple | 3/10 | cae |
| a = 1/5: c = 24/5, k = 8/5 | cumple | 5/16 | cae |

**Las fraccionarias, de golpe.** Sus números son a = 2/(K + 2) y c = (16/K) × 3K/(K + 2) = 24a: *cumplen la segunda regla en todos los K*. La desigualdad falla por

    1 − 2ak = (K − 2)² ÷ (K + 2)²

Solo K = 2, la supercuerda, sobrevive. *Esto vale si los giros son corrientes locales de un lado.* Coincide con lo que encontró la literatura por otro camino.

## 4. ¿Es especial D = 4? (R14386)

Sin usar el gravitón, solo giros, empujones y probabilidades positivas:

| D | Giros transversales | Valores posibles de k |
|---|---|---|
| 6 o más | no conmutan; nivel entero | 0 y 1 (k = 2 daría contenido 0) |
| 5 | nivel en medios | 0, 1/2, 1 y 3/2 no quedan excluidos |
| **4** | un solo giro; nivel libre | **toda la línea 0 ≤ k < 2 no queda excluida** |
| 3 | ninguno | sin condición |

- **D = 4 está menos atado, no más.** El gravitón es lo que cierra la línea.
- «No excluido» no es «existe»: solo he usado las condiciones de la sección 2.
- En D = 6 podría haber dos niveles distintos; los empujones los obligan a ser iguales.
- **Para el tercer paso:** nada. Esta libertad desaparece en cuanto hay gravitón.

## 5. La supercuerda, deducida en D = 4 (R14387)

Lado con k = 1. El estado de giro 1 y coste 1/2 satura la desigualdad: es un fermión complejo libre, e^{±iH}. Falta Rⁱ.

1. Rⁱ tiene peso 2 y giro ±1. Luego R^± = e^{±iH} G^±, con G^± del interior y peso 3/2. Sea G⁺ = G₁ + iG₂.
2. [R⁺, R⁻] tiene que dar giro × energía del interior, para todo valor del giro. El término (∂H)² × (corriente de peso 1) no puede cancelarse: esa corriente es cero.
3. La parte que queda da G₁G₁ + G₂G₂ ~ 2T: el álgebra de la supersimetría de superficie, con c = 9 en el interior.
4. Sobra :G₁G₂: = ½ ∂K, con K el polo simple de G₁ con G₂. Con un giro de fase de H se logra ⟨G₁G₂⟩ = 0. Aplicando G₁ con modo 3/2 a los dos miembros queda ‖G₁‖² G₂ = 0.
5. Luego hay **una sola** G real, con GG ~ 2T. *Es la supercuerda.*

**Límite.** Está hecho para D = 4. Para D mayor hay más términos posibles en Rⁱ y no los he recorrido.

## 6. Comprobación por código (R14388)

| Prueba | Estados que fallan |
|---|---|
| Fórmula de la sección 2 en seis casos (c, k), n = 1, 2, 3 | ninguno |
| 24 posiciones, a = 1, hasta nivel 2 | 0 de 349 |
| 23 posiciones | 2 de 323 |
| Supercuerda en D = 4, a = 1/2, identidad completa hasta nivel 2 | 0 de 575 |
| Un par interior menos | 18 de 393 |
| Mismo contenido, sin G interior (hasta nivel 3/2) | 68 de 173 |
| Mismo contenido, con G₁ y G₂ a la vez | 189 de 575 |

Los controles fallan, como debían. *El último y el penúltimo ilustran la sección 5; no la demuestran.*

## 7. Lo impuesto, antes y después (R14389)

| Frase | Antes | Después |
|---|---|---|
| Cuerda cerrada que interactúa poco | impuesta | **impuesta** |
| El gravitón es uno de sus estados | impuesta | **impuesta**; la gravedad es un dato |
| Giros y empujones locales en cada lado | sin decir | **impuesta**, ahora explícita |
| Contenido 24, coste 1 | puestos o de libro | deducidos |
| Contenido 12, coste 1/2 | puestos o de libro | deducidos |
| Un lado sin espín propio | impuesta | **sobra** |
| La línea del axión no añade nada suyo (Ĉ = 0) | impuesta | **sobra** |
| La supercuerda en un lado | impuesta | deducida en D = 4 |
| Un lado de cada clase | impuesta | elegida por dos datos: espín 1/2 y quarks |

**Los dos datos.** Con k = 0 en los dos lados todo giro es entero: el electrón pide al menos un lado de 12. Con dos lados de 12, el doblete de quarks no cabe (Dixon, Kaplunovsky y Vafa; rehecho en core-check, parte 23, que abrió la fuente).

## 8. El tercer paso en este lenguaje (R14390)

En el lado de 12 la cuenta total es siempre 1/2, en todo sector. En el sector girado (1/6, 1/6, 1/3) se gasta así: 1/3 en girar los tres planos, y el resto, 1/2 − 1/3 = 1/6, en una vibración interna. Ese estado tiene giro propio 0. *El 1/6 es lo que queda del 1/2 después de pagar el giro interno.* No es un tercer tipo de lado: un lado con a = 1/6 no puede dar el gravitón. Por eso las reglas de los pasos 1 y 2 no lo fijan. Lo fija el interior de contenido 9, que aquí queda libre.

## 9. Impuesto, observado, deducido, contraejemplo

| Enunciado | Tipo | Confianza |
|---|---|---|
| Cerrada, poca interacción, plano, gravitón de la cuerda, corrientes locales, unitario | IMPUESTO | – |
| Gravedad, relatividad, espín 1/2, quarks | OBSERVADO | – |
| 26 con 1, y 10 con 1/2 | DEDUCIDO | *literatura* |
| c/12 + k = 2 y c = 24a en cada lado | DEDUCIDO | *simbólico*, a mano; código en seis casos |
| Solo (1, 0, 24) y (1/2, 1, 12) | DEDUCIDO | *simbólico* |
| Una sola G en D = 4 | DEDUCIDO | *simbólico*, a mano |
| Un lado con otro (a, k, c), corrientes locales y gravitón | CONTRAEJEMPLO que lo tumbaría | buscado en las fraccionarias: no lo son |
| D = 4, 1/6, los primos 2 y 3 | NO SALE | – |

**Límites.**

1. *La hipótesis más delicada es la local:* que empujones y giros sean integrales de corrientes de un lado, y que el interior no lleve carga propia de empujón. Un interior continuo podría violarla.
2. Se prueba en el sector del vacío. La identidad es de operadores y vale en los demás, pero no la he comprobado por código en un sector con espín 1/2.
3. Orden más bajo. No uso la suma sobre superficies: c = 24a sale igual.
4. 26 y 10 son topes de D. El resto del contenido, 22 y 9 en D = 4, queda libre.

**Veredicto.** *24, 12, 1 y 1/2 salen de la gravedad y la relatividad*, dentro de una cuerda cerrada que interactúa poco. No es solo el cálculo de libro: vale con cualquier espín propio y cierra la lista. Pero sigue siendo la misma cuenta, ampliada, y no acerca el 4.

## 10. Propuestas para el registro

- **R14380** (literature): Closure of the boosts in light-cone gauge gives D = 26 with first cost 1 and D = 10 with first cost 1/2; interiors with no spin of their own are known (hep-th/9712207)
- **R14381** (symbolic): For one side with own rotation level k, content c and intercept a, closure of the boosts on a single oscillator forces c/12 + k = 2 and c = 24 a, hence 2a + k = 2, in any D of at least 4
- **R14382** (symbolic): With positive norms a massless state gets own helicity s from one side only if s^2 <= k (2 - k), so at most one unit per side and spin two in total
- **R14383** (symbolic): If the graviton is a state of the string, the only sides are (cost, level, content) = (1, 0, 24) and (1/2, 1, 12); "one side has no spin of its own" is no longer imposed
- **R14384** (symbolic): The odd solutions with content 18, 8, 6, 24/5 and 4 obey the rule at levels 1/2, 4/3, 3/2, 8/5 and 5/3 and fail the bound; (18, 1) and (6, 2) break the rule itself
- **R14385** (symbolic): Fractional superstrings obey c = 24 a for every K and miss the helicity bound by (K - 2)^2 / (K + 2)^2, so only K = 2 has local rotation currents and a graviton
- **R14386** (symbolic): Without the graviton D = 4 is less constrained: levels 0 and 1 only for D of at least 6, half-integers in D = 5, a whole line 0 <= k < 2 not excluded in D = 4
- **R14387** (symbolic): In D = 4 the boosts of the side with k = 1 force one real weight 3/2 current with GG ~ 2T on the interior of content 9: the worldsheet supersymmetry of the superstring is deduced
- **R14388** (symbolic): Exact check of the full identity up to level 2: no failure in 349 states with 24 bosons and in 575 of the D = 4 superstring; four controls fail
- **R14389** (literature, symbolic): Given spin 1/2 and the quark doublet, the closed weak string with a graviton has one side of each kind; the axion relation c_L - c_R = 12 (k_R - k_L) is the difference of the two rules
- **R14390** (symbolic): The 1/6 of step three is what is left of 1/2 after paying 1/3 for the inner turn, with own helicity 0; it is not the cost of a third kind of side
- **R14391** (heuristic): VERDICT: 24, 12, 1 and 1/2 follow from the graviton, boosts and positivity in a weakly coupled closed string; D = 4 and the third step do not

Dependencias: R14382 a R14387 de R14381; R14389 de R14383 y R14320. Enmienda propuesta a R14323: sus hipótesis «un lado sin espín» y «ningún término propio» sobran con R14381.

## 11. Siguiente paso

Uno, y no es otro cálculo de dimensiones: **un lector hostil de la hipótesis local** (límite 1). Pregunta concreta: si el interior tiene energías separadas, ¿son siempre los empujones corrientes locales de un lado? Si es así, lo impuesto se queda en «cerrada», «interactúa poco» y «el gravitón es suyo». Para el 4 hay que buscar en el interior de contenido 9, no en los lados.

**Mapa:** ninguna cuerda cambia de estado.
