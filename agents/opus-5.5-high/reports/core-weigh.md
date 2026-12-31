**(W) SE ENCOGE, NO SE CAE. Basta pedir esto: «al estirar la cuerda, sus densidades se mezclan solo con un número finito de campos». Que cada campo tenga una talla propia, sin logaritmos, sale entonces solo.** *A mano, un autor, sin lector; el álgebra, por programa.* **La cuenta no baja:** es una frase más pequeña en el sitio de otra. 11 filas, 8 suposiciones, 30 frases.

> **Nota del 31 de diciembre de 2026, integración 103.** Registrado como R16710 a R16716. (W₀) está en la octava edición de [core-law](core-law.md). *Corrección:* el punto 2 de la sección 3.4 (R16713) es falso para algunas elecciones del campo V (R16783); lo que el paso F necesita está en R16798.

- **Eslabón de la ley:** Lema 2, pasos B a F. De ahí cuelgan 24, 12, 26, 10 y «no 8». **Decisión en 4D que cambia:** cuánto hay que suponer para llegar al 4.
- **Impuesto:** filas 3, 4, 5, 7, 9, 11 (con el campo V, sin (W)) y 12; (S′), (J), (R), (O); y la frase nueva, **(W₀)**.
- **Deducido:** «presión = energía», sin tallas; la talla 2 de las densidades; que no hay logaritmos; la talla izquierda y la derecha por separado.
- **Seguir o cerrar:** **se cierra.** Queda supuesto un solo punto: que no haya una *franja continua* de tallas en las densidades. No tengo ejemplo que lo rompa, ni prueba.

# core-weigh: ¿cuánto de (W) queda por suponer?

## Media página para el propietario

1. **La pregunta.** Cada temblor pequeño de la cuerda tiene una talla: si estiras la cuerda al doble, el temblor cambia por un número fijo. Lo suponíamos para todos, y con dos tallas, una por cada sentido de giro.
2. **Primer recorte.** Las dos tallas separadas no hacen falta. Salen al final, cuando ya sabemos que unos temblores corren a la izquierda y otros a la derecha.
3. **Segundo recorte.** Tampoco hace falta para todos los temblores. Solo para tres: cuánta energía hay en cada punto, cuánta corre y cuánto empuje lleva. Los que aparecen al unirse dos cuerdas ya traen su talla en otra suposición, (O).
4. **Tercer recorte.** Para esos tres no hace falta decir que tienen talla. Basta decir que, al estirar, se mezclan con unos pocos compañeros. *Un temblor que corre en un solo sentido solo choca consigo mismo en un punto. Si su talla llevara un logaritmo, chocaría también lejos.* Eso está prohibido: nada va más rápido que la luz de la cuerda.
5. **Lo que queda.** «Unos pocos», y no una lista sin fin. Eso lo seguimos suponiendo.

---

*Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R16710 a R16716, propuestas. Lee core-final @ 1689204f; comprobado que 6215f48f no cambia el Lema 2. Leídos antes: R16181, R16085, core-review32, core-onecut y core-blind2. Programa: [core_weigh.py](../scripts/core_weigh.py).*

## 1. Las palabras que ganan (inglés, para la fila 11)

> **(W₀)** *The densities of energy, turn and stretch can be chosen so that stretching the string turns the improved densities h, j, g of step C into combinations of finitely many local fields.*

*La elección es una sola, la misma en todas las cuerdas, y es la que usan (S′), (J) y (O).* **Está estrictamente dentro de (W):** si cada campo local es suma finita de campos con talla, su familia al estirar es finita. Al revés no. (W₀) no dice nada de los demás campos, ni que haya tallas, ni que falten logaritmos.

## 2. Dónde se usa (W) hoy

«Discreto» = lista de tallas sin franjas continuas. «Finito» = finitos campos en cada talla.

| Sitio | Qué usa | ¿Total o separado? | ¿Discreto? | ¿Finito? | Quién lo paga ahora |
|---|---|---|---|---|---|
| L2 A | nada | – | – | – | – |
| L2 B, el estiramiento es continuo | que actúe con matrices finitas sobre lo que genera el álgebra | total | no | la familia | (W₀) y (O) |
| L2 C, quitar lo que no pesa 2 | proyectar h, j, g | total | **sí** | la familia | **(W₀)** |
| L2 C, ρ = ω²f(r) | talla 2 sin logaritmo | total | – | – | deducido, 3.2 y 3.3 |
| L2 C, el campo V | *nada:* antes se le daba peso 1 | – | – | – | sobra, 3.1 |
| L2 D | la talla de cada campo que se mira | total | no | no | 3.3 para T; (O) para los de unión |
| L2 E | talla 2 exacta de T | total | no | no | 3.3 |
| L2 F | la talla total de cada campo de unión | total; **T hace el reparto** | sale | sale | (O) |
| L4, L6, 4.2, 4.3 | tallas de C_w; las de sus trozos sin X, por resta | separado, *ya deducido en F* | no | suma finita | (O) y L2 F |
| (O) | la frase «campos C_w de peso w» | total | – | suma finita | ella misma |

**«Separado» ya no hace nada.** core-blind2 lo usaba para suplir a V; con V en la fila 11 sobra.

*Para que nadie lo lea de más:* la talla de los campos de unión **no se ha deducido del todo**. La dice (O), y (O) no crece: esas palabras ya estaban. Ver 4.

## 3. La prueba

Todo en la línea del paso B. δ = lo que hace el estiramiento a un campo en el punto 0.

**3.1 Presión = energía, sin tallas (R16711).** Las tres leyes locales (energía, giro, estiramiento) dan k − h = ∂ₜVᵗ + ∂_σV^σ. El cambio h + ∂_σV^σ, j − ∂ₜV^σ, g + ∂_σVᵗ, k − ∂ₜVᵗ guarda H, P y las dos primeras leyes, y da k = h. La densidad del estiramiento queda **t·h − σ·g**, más una derivada pura. *Programa: exacto. core-final separaba antes por pesos; el orden bueno es el contrario.*

**3.2 Solo cuenta la talla 2.** Por (W₀), h, j, g viven en una familia finita que δ no abandona. Se parte en trozos, uno por valor propio w de δ; cada trozo puede llevar aún un logaritmo, δ = w + n, con n nilpotente. Cada trozo es una combinación finita de h, j, g estirados, luego sigue siendo un campo local.
- Las leyes valen trozo a trozo.
- H y P cambian de talla en 1 exacto, y el estiramiento en 0. Luego ∫h_w, ∫g_w y ∫σg_w no mueven ningún campo si w ≠ 2. Se tiran.

**3.3 No hay logaritmos en las densidades (R16712).** Sea n^m la última potencia que no anula a los tres trozos de talla 2, y supón m ≥ 1.
1. Los tres campos n^m h, n^m j, n^m g cumplen las mismas leyes, el mismo cono, y tienen talla 2 **exacta**. Para ellos vale el paso C tal como está escrito. Así T′ = n^m(h ± g)/2 corre en un solo sentido.
2. Mira el conmutador, en la calma, de T′(x) con (h ± g)/2 en 0. T′ solo depende de σ ∓ t. Si σ ∓ t ≠ 0, se puede mirar en t = 0, fuera del cono: es cero. **Está todo en un punto**, luego su espectro es un polinomio en ω.
3. Pero estirar da ese espectro: ω³[c′ (ln ω)^m/m! + potencias menores de ln ω], con c′ω³ el espectro de T′ consigo mismo.
4. Un polinomio no lleva logaritmos: c′ = 0. Luego T′|0⟩ = 0, y por B, T′ = 0. Contradicción. **m = 0.** ∎

*Programa:* para ω³(ln ω)^m el conmutador fuera del punto es 0 con m = 0, y 3π/x⁴ con m = 1; con m = 2 y 3 tampoco se anula.

Con talla 2 exacta para h, j, g, el resto del paso C, D y E sigue palabra por palabra.

**3.4 Ni en ninguna otra familia finita (R16713).** *Es el argumento limpio que pedía el encargo. Usa T, así que no es un círculo: va después de 3.3 y E.*
1. Sea K un campo local de una familia finita bajo δ. Con T y T̄ hay además un operador E = L₁ + L̄₁ sobre los campos en un punto, que baja la talla en 1. No hay tallas negativas (D, para el campo de arriba de cada logaritmo). Luego la familia 𝓕 que generan δ y E sigue siendo finita.
2. El giro de la línea alrededor del punto complejo i, R = ½∫(1 + x²)T en los dos lados, es **simétrico** y mata la calma.
3. Los vectores φ(i)|0⟩, con φ en 𝓕, forman un espacio finito que R no abandona. Ahí R actúa como iδ + E/2, salvo un número. Eso es iδ visto en otra base (programa).
4. Un operador simétrico en un espacio finito con normas positivas se diagonaliza, con valores reales. Si φ(i)|0⟩ = 0, entonces φ = 0, por traslación y B. **Luego δ se diagonaliza en 𝓕: ni logaritmos ni tallas complejas.** ∎

*Por qué fallaba sin T:* el par K, ln(−□)K tiene normas positivas, es local y se mezcla al estirar. Positividad y estiramiento no bastan. *Con el giro R sí:* obliga a que el campo de abajo tenga norma cero.

## 4. Los dos caminos del encargo

**(a) ¿Da (O) las tallas de los campos de unión? Sí para lo que se ve en vuelo (R16714).** Estirar a la vez la corta y la larga lleva V_ε a V_λε por un factor común (filas 9 y 12). Un desarrollo en potencias de ε es único: el coeficiente de ε^p tiene que cambiar con λ^p. Eso es talla definida. *Más aún:* basta que sea una suma finita de funciones de ε por campos; la familia es finita, y 3.4 quita los logaritmos.
**Límite:** en vuelo solo se leen elementos de igual energía. No se ven los trozos que son derivadas puras, ni los campos ocultos. Para esos, la talla la dicen las palabras de (O). *No propongo quitarlas.*

**(b) ¿Dan h y g su talla por la fila 9? Solo sus sumas.** Energía ∝ 1/longitud fija ∫h, no h. A h se le puede sumar un campo oculto: j = ∂ₜ²χ, h = −∂ₜ∂_σχ, g = ∂_σ²χ cumple las dos leyes y no mueve nada, *con cualquier χ* (programa). Si χ tiene una franja continua de tallas, 3.2 no puede separarla.

**Lo que he intentado para quitar también (W₀), sin éxito:**
- *Mirar desde muy lejos.* Estirando sin fin, χ se apaga y queda T. Pero T sería un *límite* de campos, y el paso B solo vale para polinomios. Haría falta un (S′) más fuerte.
- *La fila 4.* Cuenta cuerdas, no campos. De finitas cuerdas bajo cada masa no sé pasar a finitos campos bajo cada talla sin decir que cada campo es un estado de un anillo. Eso es la cláusula de core-onecut, que pide más.

## 5. Superficies conocidas sin tallas limpias, o sin reglas conformes (R16715)

| Superficie | Qué fila rompe | Fuente |
|---|---|---|
| Riva y Cardy: elasticidad en dos dimensiones | **5:** normas negativas; y su energía no es positiva. Lo dicen ellos | [hep-th/0504197](https://arxiv.org/abs/hep-th/0504197), leído |
| Vector libre sin regla de gauge | **es la misma**, según la fuente | [1101.5385](https://arxiv.org/abs/1101.5385), introducción leída |
| Vector gaussiano con norma positiva | **11:** no tiene densidad de energía | la misma |
| Campo libre generalizado, y el par con logaritmo | **11:** igual | a mano; coincide con core-blind2 |
| Modelos no compactos, tipo Liouville deformado | «suelen» romper **5**, según la fuente | la misma; *no abiertos los originales* |
| Maxwell libre en 3, o en 5 o más dimensiones | no toca: no es una superficie | la misma |
| Posición Y sin círculo | **4:** infinitas cuerdas bajo cada masa. *Es la franja continua más sencilla* | a mano |

La misma introducción dice que en dos dimensiones esa lista es completa: normas positivas, densidad de energía **y lista discreta** dan las reglas conformes. La lista discreta es también la hipótesis 5 de [1403.4742](https://arxiv.org/abs/1403.4742). *Es decir: lo que queda supuesto aquí es lo mismo que suponen ellos, solo para tres campos.*

**Un ejemplo que rompe (W) y no (W₀):** en una posición enrollada en un círculo, el campo Σ e^(−n⁴) cos(nY/R). Mezcla infinitas tallas y no estorba. *A mano; es un campo muy singular a corta distancia.*

**Un ejemplo que rompa solo (W₀): no lo tengo.** Tampoco prueba de que no exista.

## 6. Qué cambiar en core-final (no lo he tocado)

1. **Fila 11:** (W₀), sección 1, en lugar de *«Local fields have definite, separate weights»*.
2. **L2 B:** «continuous in ℓ by (W₀) and (O)».
3. **L2 C:** primero «Pressure = energy», sin «with V of weight 1»; luego 3.2 y 3.3; luego «Only r = ±1».
4. **L2 F:** «Each has one total weight w (O)».
5. **Sección 5:** nombre, «few partners»; en palabras llanas, *«stretching the string mixes its energy density with finitely many fields only»*.

**La cuenta, con la regla de core-final:** (W) es uno de los 19 trozos y una de las ocho con nombre. (W₀) ocupa su sitio. **19 + 11 = 30, y 8.**

## 7. Límites

1. Un autor, a mano, al nivel de un texto de física: dominios y conmutadores como en los libros. El programa solo comprueba el álgebra de 3.1, 3.3, 3.4 y 4(b).
2. **El punto más débil:** 3.3, paso 1. Pide que el paso C de core-final, sin leer aún por nadie, valga para el trío n^m(h, j, g). Solo usa las dos leyes, el cono, normas y talla 2, y las cuatro se heredan.
3. (W₀) dice «se pueden elegir». Si la densidad elegida para la energía no fuera la de (S′) o (O), habría que repetir esas frases con la nueva.
4. No he rehecho las listas de campos de L4 y L6. No toco (J), (R) ni (S′).
5. Ejecutado: core_weigh.py y ruff. Ni pytest ni Lean.

## 8. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R16710 | VERDICT: in Lemma 2 the assumption (W), definite separate weights for all local fields, can be replaced by the strictly smaller (W0), that stretching turns the densities of energy and turn into combinations of finitely many local fields; the weights of joining fields stay in the words of (O); count unchanged, 11 rows, 8 named, 30 sentences | heuristic, by hand; one author, unread; amends R16181 |
| R16711 | With the local field V of the stretch, pressure equals energy after an improvement that uses no weights, and the stretch density becomes t h - s g up to a total derivative | symbolic; core_weigh.py; amends R16481 |
| R16712 | If the densities lie in a finite family under the stretch, they carry no logarithm: the top logarithmic partner runs one way, so its commutator with the density sits at one point, while w^3 (log w)^m does not | symbolic, by hand; Fourier control in core_weigh.py |
| R16713 | Once T and T-bar exist, any finite family of local fields under the stretch has real weights and no logarithms, because the turn about a complex point is a symmetric operator on a finite space of positive norm | symbolic, by hand; algebra in core_weigh.py |
| R16714 | An expansion of the joining in powers of the short length gives each coefficient a definite total weight, for what is seen between strings in flight; pure derivatives and unseen fields are not reached | symbolic, by hand; conditional on (O) |
| R16715 | Known surfaces with scale but without conformal rules break positive norms (elasticity, the free vector without gauge rule) or have no energy density (Gaussian vector, generalised free fields); a position without circle breaks row 4 | literature (hep-th/0504197; 1101.5385, introduction) and by hand |
| R16716 | OPEN: that the densities hide no continuous band of weights is not deduced; energy as 1/length fixes only their integrals, and row 4 counts strings, not fields; no example breaking only this is known | open problem |

**Dependencias:** R16710 de R16711 a R16714, R16181 y R16199; R16711 de R16481; R16712 de R16711 y R16188; R16713 de R16712; R16714 de R16199 y R16518; R16716 de R16085. Libres: R16717 a R16729.

**Mapa:** ninguna cuerda cambia de estado. Ley, tronco: *vivo*.

## 9. Siguiente paso

Que otro lector ataque 3.3. *Pregunta exacta:* ¿hereda el trío n^m(h, j, g) todo lo que usa «Only r = ±1», también que r²f sea localmente finita en r = 0? Si dice que sí, el autor de core-final aplica la sección 6.
