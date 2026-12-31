**(S′) NO SE DEDUCE, NI ENTERA NI POR MITADES. Pero se puede pedir menos: basta con cada campo y con productos de dos, no con todos los polinomios. Y hay un ejemplo exacto que rompe las dos mitades: una posición en una cuesta.** *A mano, con un control exacto por programa. Un autor, sin lector.*

> **Nota del 31 de diciembre de 2026, integración 103.** Registrado como R16690 a R16696. (S′) no se deduce; la forma corta es una propuesta, sin adoptar.

- **Eslabón:** Lema 2, paso B, «al alargar la cuerda, el trozo sigue teniendo reglas». De ahí cuelgan 24, 12, 26 y 10.
- **Impuesto:** filas 4, 5, 7, 9, 11 y 12, con (W), (J) y (O), en las palabras de core-final @ 461cbfb6.
- **Deducido:** el Lema 2 con una frase más corta que (S′); y que (W), normas positivas, una velocidad y las reglas de cada lado, juntas, *no* dan (S′).
- **Decide:** *se cierra.* Si algo de la lista puede pagar (S′), tiene que usar la fila 4. No he encontrado cómo. **La cuenta sigue en 8.**

*Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R16690 a R16696, propuestas. No reclamo novedad. Decisión 4D: con qué frase se sostiene el primer paso de 26 → 10 → 4. Programa: [core_tremor.py](../scripts/core_tremor.py), segundos.*

## Media página, por pasos

1. **La pregunta.** Miro un trozo fijo de una cuerda en calma y hago la cuerda cada vez más larga. *¿Puede el temblor del trozo crecer sin tope, o apagarse?* Hoy suponemos que no.
2. **Un cambio de mirada.** Alargar la cuerda con el trozo fijo es lo mismo que dejar la cuerda quieta y mirar un trozo cada vez más pequeño.
3. **El ejemplo.** Imagina que la cuerda tiene una posición sobre una cuesta. Cada vez que miras un trozo más pequeño, lo ves un poco más abajo. *Con el doble de largo, un escalón; con el cuádruple, dos; con ocho veces, tres. No se acaba nunca.*
4. **Qué se ve desde el trozo.** Lo que pesa cuesta arriba se apaga. Lo que pesa cuesta abajo crece. **Las dos mitades fallan a la vez**, y todas las demás reglas de la superficie se cumplen.
5. **Por qué no es una cuerda nuestra.** Una cuesta sin fin da infinitas cuerdas por debajo de cada masa. *Eso lo prohíbe la fila 4.* Con un interior de tamaño finito no hay sitio adonde caer. Es lo que creemos que pasa, *pero no lo he demostrado.*
6. **Lo que se gana.** Repasé dónde se usa la suposición. No hacen falta todos los productos de temblores: basta cada temblor solo, y que dos a la vez no crezcan. *Se supone lo mismo en menos casos.*

## 1. Lo ya intentado

1. *Compacidad* (core-settle, core-checkg): da el límite si ya hay tope. No da el tope.
2. *Pocos estados en un anillo* (core-settle 6.1): falta que cortar la cuerda cueste algo que no dependa del largo.
3. *Límite de escala de Buchholz y Verch* (core-settle 6.3): parte de una calma que no cambia al estirar, que es lo que se busca.
4. *Cortar y pegar* (core-onecut): da (S′), pero pide cinco cláusulas. *En M50-26* (core-exists2): se cumple, usando las reglas de cada lado.
5. *Anillo finito* (core-blind2, R16636, **sin leer**): lo que mata a la calma es cero. No sobrevive solo al límite.

## 2. El ejemplo (R16690)

Una posición libre X en la superficie, con la densidad de energía corregida por una pendiente Q real:

> Lₙ = ½ Σ :aₙ₋ₘaₘ: + i(Q/√2) n aₙ,  c = 1 + 6Q²
> V_α = exp(2αX), α real, con pesos (Δ, Δ), Δ = α(Q − α)

El álgebra es la que generan T, T̄ y V_α. *Estirar el trozo es mover X: X → X − Q ln ℓ.*

| se pide | ¿se cumple? |
|---|---|
| normas positivas, Lₙ† = L₋ₙ | sí, comprobado con el programa |
| Virasoro con c > 0 | sí, comprobado |
| pesos reales y separados (W) | sí, comprobado para V_α |
| una velocidad, H ≥ \|P\| − const/ℓ | sí: X es libre, y dos V conmutan fuera del cono |
| H y P, sumas de densidades | sí |
| **fila 4, finitas cuerdas bajo cada masa** | **no:** el momento de X es continuo. *Tampoco hay un estado de calma con norma: se usa un paquete de poca energía* |
| uniones con el gravitón (7 y 12) | *no construidas* |

El producto de n campos cambia con el largo por su exponente total A = 2α₁ + 2α₂ + …, contado en X: su valor medio va como ℓ^(−A(Q − A/2)). En un temblor cada campo cuenta dos veces. Con Q = 0,8, potencia de ℓ medida entre ℓ = 10³ y 10⁵ (sale igual que la fórmula en cuatro decimales):

| α | peso total de V | temblor de un campo | temblor de un producto de dos |
|---|---:|---:|---:|
| Q/8 | +0,14 | −0,24: **se apaga** | −0,32: se apaga |
| Q/4 | +0,24 | −0,32: se apaga | 0 |
| Q/2 | +0,32 | 0: ni crece ni se apaga | +2,56: **crece** |
| −Q/8 | −0,18 | +0,40: **crece** | +0,96: crece |

**Qué enseña.**
- *Las dos mitades fallan* con T, (W), normas, conos y energía en su sitio. **Ningún argumento que use solo eso puede dar (S′).** Los pesos negativos también aparecen: «peso ≥ 0» es de verdad cosa de (S′).
- *Contesta en parte a R16126*, que buscaba un campo que se apaga. Lo hay con normas positivas, pero sin la fila 4.
- *Un campo no basta para los polinomios:* con α = Q/2 el campo se porta bien y su producto no.
- La superficie de Liouville tiene los mismos exponentes de pesos, una pared en vez de cuesta libre, y también un continuo (*de memoria; no la uso*).

## 3. «No crece»

**Qué queda sin saber.** Para un campo de peso w, el temblor es ℓ^(−2w) × G(1/ℓ), con G un número del anillo de largo 1 mirado a distancia 1/ℓ. (S′) dice que G(s) va como s^(−2w). *Lo único desconocido es ese exponente.*

**¿Lo acota la fila 4? No por el número de estados altos.** Quita la cuesta y enrolla X en un círculo: a cada nivel hay el mismo número de vibraciones que en el ejemplo. Lo que cambia es cuántos momentos hay, *finitos o infinitos.* Además la fila 4 dice cuántos estados hay, no cuánto pega un campo entre ellos.

**Cuánto cuesta cortar, con T en la mano (R16693).** Con Virasoro hay un cambio de coordenadas del anillo que agranda el trozo ℓ veces y lo deja en un anillo de largo fijo. Su energía por lado es, para ℓ grande,

> (c/48π) ∫(x″/x′)² dy ≈ c (ln ℓ)² / (24π g),

con g el ancho de cada una de las dos zonas de empalme, en un anillo de largo 2π. *No está acotada, pero crece muy despacio.* Consecuencia, condicional: **si cada campo suavizado crece a lo sumo como una potencia de la energía, su temblor crece a lo sumo como una potencia de ln ℓ.** Entonces no hay pesos negativos. *No lo cambio por (S′):* la potencia es otra suposición, llega después de Virasoro, y deja vivos los logaritmos, como el de X sin cuesta.

## 4. «No se apaga»

**Qué término puede llevar la norma.** Con O de peso w, los términos del conmutador son campos C de peso u. En el anillo su valor medio es (número) × ℓ^(−u). El de u = 0 no se apaga: es el término numérico. Si falta, la norma la lleva alguno con u > 0, y el temblor cae como ℓ^(−u).

**¿Puede uno de peso u > 0 sostener toda la norma, a todo largo? Sí.** En el ejemplo es V_2α. *La energía ≥ 0 no lo impide.*

**Lo que sí sale, cuando el campo corre a un solo lado (R16692; usa la sección 2 de core-blind2, sin leer).**
1. *Sin ningún término con valor medio en la calma, el campo es un número.* Los dos órdenes del producto dan la misma función en todo el anillo. Uno solo tiene energías ≥ 0 y el otro ≤ 0. Queda la energía 0: el campo no depende del punto.
2. *Si lo lleva un campo C dominante a frecuencia alta, C ≥ 0 en todos los estados.* A frecuencia alta uno de los dos órdenes se anula y el otro es una norma.
3. *Si el campo es T:* sin término numérico, c = 0, y entonces T = 0 por el determinante del segundo nivel (*conocido, de memoria*). **Una vez que hay Virasoro, la energía no se apaga: eso no hay que suponerlo.**
4. *Otro campo de un lado, con c > 0:* no lo he cerrado.

**¿Ayuda el gravitón?** La identidad de core-blind2 lleva «es cero» de una cuerda a otra. *No lleva «es pequeño».* Un campo que se apaga no es cero en ningún anillo, así que en el gravitón tampoco: no hay choque. Que su nivel sea finito es la fila 4 otra vez.

## 5. ¿Hacen falta todos los polinomios? No (R16691)

> **(S″)** *En un trozo fijo de una cuerda en calma cada vez más larga, el temblor de cada campo local ni crece sin tope ni se apaga, y el de cada producto de dos no crece sin tope.*

*Campo local* = densidades y campos de unión, sus derivadas, sus sumas, y los coeficientes de sus conmutadores en un punto. Esos coeficientes ya son polinomios de 𝒜(I): (x − y)ˡ se abre en una suma finita de productos. **Luego (S′) da (S″), y (S″) no pide nada nuevo.**

| paso del Lema 2 | qué usa de la recta | ¿basta (S″)? |
|---|---|---|
| A | nada | sí |
| B | *en vez del estado entero,* las funciones de dos campos: tope, media en ln ℓ, normas, estirar, H ≥ \|P\| | sí |
| C | dos campos; (∂ₜh + ∂_σg)\|0⟩ = 0 ⇒ ese campo es cero | sí. *Con el arreglo de core-blind2, sección 4, sin leer* |
| D | medida de dos campos. Peso 0: O(f) con ∫f = 0 se apaga ⇒ ∂O = 0 ⇒ número | sí |
| E | pesos ≥ 0 de los coeficientes; H y P mueven T, y eso fija O₁ | sí |
| F | la función de dos campos respeta el estirar de *un solo lado* | sí, con el tope de los productos de dos: líneas de abajo |
| G | A | sí |

**F, las líneas nuevas.** Ya hay Virasoro en cada anillo, por E y A.
1. Sea X_L = ∫ x χ(ln|x|/L) T(x) dx, con χ(u) = 1 si u ≤ 1 y 0 si u ≥ 2: estira la izquierda cerca del trozo y se apaga despacio. En la calma, ‖X_LΩ‖² ≈ const·c/L, más algo que se va con ℓ. *Primero ℓ → ∞, luego L → ∞.*
2. |ω([X_L, K†K′])| ≤ ‖X_LΩ‖ · (‖K†K′Ω‖ + ‖K′†KΩ‖). El segundo factor tiene tope por (S″). Queda 0.
3. Con pesos (h, b) separados, la función de dos campos es x₋^(−2h) x₊^(−2b). De ahí h, b ≥ 0 y h − b entero. Si b = 0, ∂₊K se apaga, luego es cero.

*La queja de Astra, «dos campos pueden temblar bien y su diferencia apagarse», está atendida: la diferencia es una suma de campos.* Los productos de tres o más no los usa ninguna línea que haya encontrado.

**¿Es más débil de verdad?** Como frase, sí: (S′) la contiene. *No sé si alguna cuerda de la lista cumple una y no la otra.* **Es la misma suposición con menos casos. No resta una de la cuenta.**

## 6. ¿Hay otra frase menor?

| candidata | veredicto |
|---|---|
| «la calma es una» | **no paga.** En cada anillo ya hay finitos estados en el suelo (fila 4), y core-final elige uno |
| «hay un hueco» | **no paga.** La fila 4 ya lo da en cada anillo, y baja como 1/ℓ |
| «cortar cuesta lo mismo sea cual sea el largo» | *daría (S)*, pero pide más (core-settle 6.2). La cuenta de la sección 3 da (ln ℓ)² |
| «la recta sin fin tiene una calma donde solo el cero es cero» | es lo que se usa, y (S′) la da por B. *Un poco menor, pero la misma idea:* no propongo el cambio |

**Lo que falta, dicho claro:** *que con finitas cuerdas bajo cada masa el trozo no pueda caer sin fin al mirarlo más de cerca.* No tengo prueba ni contraejemplo. Un contraejemplo sería una superficie de energías separadas que no tenga calma en la recta.

## 7. Límites

- A mano salvo la sección 2. Dominios y conmutadores a tiempo igual, al nivel de un texto de física.
- El programa comprueba el álgebra en niveles 0 a 2 con modos hasta ±3, el peso de V hasta nivel 5 sobre el estado más bajo, y los exponentes con cuatro valores de α. *Las potencias se siguen de la función libre conocida: es un control de la cuenta, no una prueba nueva.*
- El ejemplo **no** es un contraejemplo a la ley: rompe la fila 4, no tiene calma con norma y no lleva uniones.
- (S″) depende de leer (W) como pesos (h, b) separados, igual que el paso C de hoy.
- *Lo más débil:* sección 5, paso F, línea 1, y que ninguna otra línea de la ley use productos de tres. Busqué en los lemas 4 y 6: citan pesos, números y campos de un lado, no la recta.
- No he tocado (J), (R) ni el −2. No he editado core-final ni core-law.

## 8. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R16690 | A free position with a real background slope Q keeps positive norms, locality, H ≥ \|P\| − const/ℓ, Virasoro with c = 1 + 6Q² and real separate weights, and breaks both halves of (S′): real exponentials fade or grow on a fixed piece as powers of the length; it breaks row 4 and has no normalisable calm state; joinings not built | symbolic; core_tremor.py |
| R16691 | Lemma 2 needs (S′) only for local fields (both halves) and for products of two (no growth), not for every polynomial | symbolic, by hand; one author, unread |
| R16692 | On a ring, a one-sided field whose commutator with its conjugate has no term with a mean value is a number; if a field of positive weight dominates that commutator at high frequency, it is positive in all states; with Virasoro, the energy density itself cannot fade unless it is zero | symbolic, by hand; uses the unread section 2 of core-blind2 |
| R16693 | With Virasoro, a piece magnified ℓ times fits in a ring of fixed length at an energy of order c (ln ℓ)²; if smeared fields grow at most as a power of the energy, tremors grow at most as a power of ln ℓ and no weight is negative | heuristic, by hand; conditional |
| R16694 | The growth of the number of states at high level cannot by itself bound the tremors: the sloped position and a position on a circle have the same oscillators at each level | symbolic, elementary |
| R16695 | "The calm state is one" and "there is a gap" add nothing to row 4 on finite rings and do not replace (S′) | bookkeeping, by hand |
| R16696 | OPEN: whether finitely many states below each energy on every ring exclude a field that fades or grows on a fixed piece (narrows R16126) | open |

**Dependencias:** R16691 de R16122, R16187 y R16633; R16692 de R16636; R16693 de R16125. **Mapa:** ninguna cuerda cambia de estado. Ley, tronco: *vivo*.

**Siguiente paso.** *Ninguno en esta línea: era una sola pasada.* Si alguien lee la sección 5 y la acepta, core-final puede cambiar «y de cada suma fija de productos» por «y el de cada producto de dos no crece». La cuenta seguiría en 8.
