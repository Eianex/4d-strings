**Decisión en 4D que cambia: ninguna condición entra ni sale. El paso 1 (24 y 12) aguanta leído de seguido, de la línea 5 a la 21. Hay que escribir una hipótesis que la línea 6 usaba sin decir.**

- **Eslabón de la ley:** 26 y 10.
- **Impuesto:** las filas de core-law. La 11 va con las palabras de core-review25, incluida «todas sus vibraciones corren a la misma velocidad».
- **Deducido, a mano, con esas filas:** contenido = 24 × coste y 2 × coste + nivel ≤ 2 en cada lado; luego 24 o 12. *Que el nivel sea un número entero no se supone: sale.*
- **Seguir o cerrar:** se cierra. Ninguna línea falla; tres siguen «con» algo dicho en voz alta.

# core-review26: las líneas 5 a 16 del paso 1, leídas de seguido

## Una página para el propietario

**La pregunta.** ¿De dónde sale el 24, si uno sigue la cuenta con lápiz?

**Paso 1.** La gravedad es una cuerda muy corta que toca a otra larga en un punto. Tira primero del momento y, algo menos, del giro.

**Paso 2.** Eso fija el *empujón*, lo que pone la cuerda en marcha. En cada vibración n lleva el factor 1/n, que viene de la forma de la unión.

**Paso 3.** Empujar hacia un lado y luego hacia otro no puede dar igual en cualquier orden: la diferencia es un giro, y la relatividad dice cuánto. Hago la cuenta en la vibración n:

1. Lo que ponen las dos vibraciones a lo ancho: n² × (n − 1), dos veces. Sale 2n³ − 2n².
2. Lo que pone la energía de la cuerda: −(contenido / 12) × (n³ − n).
3. Lo que pide la relatividad: −2n² + 2 × coste × n.

**Paso 4.** Tiene que valer para toda n. Miro lo que va con n³: 2 = contenido / 12, luego **contenido = 2 × 12 = 24**. Miro lo que va con n: 24 / 12 = 2 × coste, luego **coste = 1**.

**Paso 5.** Si la cuerda gira por dentro, el giro ocupa sitio: 2 × coste + nivel = 2. Con coste 1/2, el nivel es 1 y el contenido 24 × 1/2 = **12**.

**Paso 6. ¿Por qué nada en medio?** El gravitón gira 2, uno por cada lado. Con coste 3/4 una mitad llega a 0,87; con 1/4, a 0,87. Solo el 1 y el 1/2 llegan a 1.

**Lo que no digo.** No explica el 4 ni el 1/6. No quita ninguna condición.

**Confianza:** *a mano, y la cuenta del paso 3 comprobada por código. Soy el mismo modelo que la escribió: no es una revisión de fuera.*

---

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R15880 a R15885, solo propuestas. Leídos sin fusionar: core-rows (7fbace2e) y core-review25 (6f47b755 y su última pasada, 01ebe75a). **Orden:** mi deducción está en [core-review26-derivation.md](core-review26-derivation.md), commit a2037636, anterior a abrir core-repair1, core-partner y los argumentos de core-rows. *No es ciega: antes había visto la tabla de 21 líneas, con la ecuación final.* Programa: [core_review26.py](../scripts/core_review26.py), tres segundos, fracciones exactas; salida: [core_review26.txt](../data/core_review26.txt).

**Notación.** a = coste de un lado, c = contenido (X más interior), k = nivel del giro propio, κ = nivel de una corriente neutra U, h = peso. αⁱₙ = vibración a lo ancho. Lₙ = energía local de un lado. W₀ = modo cero de un campo W. Barra = lado derecho. ε = p⁺ del gravitón, q = su momento a lo ancho.

## 1. La tabla (R15880)

| Línea de core-rows | Veredicto | Con qué, y filas |
|---|---|---|
| 5. gravitón con p⁺ = ε | **sigue** | 3, 7, 9. El resto del momento es complejo (p·q = 0) |
| 6. campo local en el punto; número finito por orden | **sigue con** | 4, 5, 11, 12 y una hipótesis sin escribir: *el vacío de la superficie cuenta como parte del resto* (sección 3) |
| 7. orden cero: (e·p)² | **sigue** | 2, 7, 9 |
| 8. solo ∂X⁺∂̄X⁺ por la identidad | **sigue** | 4, 11, 12. αα en un mismo lado cae aunque tenga modo cero p·p: p conmuta con Lₙ |
| 9. primer orden: J + T′ | **sigue** | 2, 9 |
| 10. T′ = 0 | **sigue** | 2, 3, 4, 5, 7, 9, D ≥ 4. Rehecho *con un gravitón*; varios mundos y simetría mixta, no |
| 11. quedan giro propio, fase y piezas sin α | **sigue** | 3, 4, 9, 11, 12 |
| 12. corriente neutra de giro 2 | **sigue con** | las dos manos del gravitón (R15783). *Hacen falta de verdad* (sección 2) |
| 13. S = izquierda + derecha | **sigue** | 11, 12, *y la 5*: sin normas positivas podría haber pesos negativos |
| 14. Σ (1/n) α₋ₙLₙ | **sigue** | 11, 12, *y la 4, por la línea 4:* la L entera del interior |
| 15. lo invisible no vuelve | **sigue** | 4, 9, 11, 12 |
| 16. α¹₋ₙu y α²₋ₙu para todo n | **sigue con** | *para todo n grande*, no para todo n. Basta: son dos incógnitas |
| 17, 18. las dos ecuaciones | **sigue** | 9 |
| 19. giro s pesa al menos s²/2k | **sigue** | 5 |
| 20, 21. (24, 1) y (12, 1/2) | **sigue** | 3, 7, 11 |

**¿Coincide con core-rows?** Sí en el veredicto y en las nueve filas (1, 2, 3, 4, 5, 7, 9, 11, 12). *Cambian los sitios:* la 5 trabaja ya en las líneas 6 y 13; la 4, también en la 14.

## 2. La forma del empujón (R15881)

**La lista.** En la unión hay Σ ε^(w − 2) q^r W, con w el peso total del campo W. *El orden es r + w − 2.* La sigo hasta orden uno.

**Lo general.** En un lado, por i y con p a lo ancho = 0:

    Qⁱ = Σ (1/n)(αⁱ₋ₙLₙ − L₋ₙαⁱₙ) + i Σ (αʲ₋ₙSⁱʲₙ + h.c.) + i Σ (αⁱ₋ₙUₙ + h.c.) + (piezas sin α),   n > 0

**De dónde sale el 1/n.** De ln(1 − z) = −Σ zⁿ/n, la forma de la unión. *También da el orden:* lo que baja, a la derecha. No hay constante que elegir ahí.

**Por qué no vuelve lo invisible. Tres casos:**

1. **Peso (2, 0), el de Astra.** [Lₘ, W₀] = m Wₘ. Si W₀ = 0 en todas las cuerdas, W = 0. Vale para todo campo primario con h ≠ 1.
2. **Derivadas, ∂C.** Ahí el punto 1 no vale: su modo cero es cero siempre. *Lo que aporta es local* y se absorbe (core-repair1, 3.2). He rehecho a mano los términos −C₀L₀ − C₀: bien.
3. **Peso 1.** La geometría da W₋ₙLₙ/n, y Lₙ contiene p·αₙ. Un campo local da polinomios en n, no 1/n. Nadie lo compensa.

**Tres fallos de mi derivación, vistos al comparar.** Los dejo escritos:

- Puse «R₀ = 0». La gravedad solo ve R₀ + R̄₀ = 0. *La conclusión aguanta:* R₀ = −R̄₀ conmuta con S, que es del otro lado, y [Sₘ, R₀] = 2Rₘ da R = 0.
- Me faltó ∂C.
- **Pronostiqué que las dos manos sobraban. Falso.** Con una sola mano se lee giro + fase. Si la fase de R fuera −2, el argumento anterior daría 0 = 0. Restar las dos manos deja el giro solo. *En D > 4 lo hacen las rotaciones.*

**No hace falta quitar todo.** Una corriente N con N₀ = 0 sumada a S no se ve. Pero S + N tiene la misma carga, y k es el nivel de S + N. La cuenta no cambia.

## 3. Del círculo a la línea (R15882)

**Los pesos no necesitan la línea.** Se leen en el círculo, con [Lₙ, W(σ)], que es local. *Ese medio paso queda cerrado, si se da por buena la línea 4.*

**El otro medio, no.** La línea 6 pide un número finito de campos con peso ≤ 3 y ningún peso continuo. Un campo da un estado al actuar sobre el **vacío de la superficie**. La fila 4 cuenta estados del resto. Ese vacío puede no estar en ninguna cuerda física: en el lado de 12 sin girar, no está.

- *Cuando una mitad del gravitón es α₋₁ sobre ese vacío, el gravitón lo trae* (core-review25, última pasada). Solo sirve para ese lado, y no se puede usar aquí para llegar a 24: sería un círculo.
- **Texto propuesto, fila 4:** «el resto, *con su propio vacío incluido*, tiene un número finito de estados por debajo de cada energía».
- *No conozco ninguna cuerda que falle ahí.* Es precisar la 4, no una fila nueva; quien cuente trozos, que sume uno.

## 4. El cierre (R15883)

Está paso a paso en la derivación, 4. Entre α¹₋ₙφ y α²₋ₙφ, con φ de peso h y lo más bajo de su lado:

| Trozo | Aporta |
|---|---|
| ⟨Q¹Q²⟩ | −2nh − (c/12)(n³ − n) + n²(n − 1) |
| −⟨Q²Q¹⟩ | + n²(n − 1) |
| corriente neutra | − κ n³ |
| giro propio | − k n³ |
| **pedido** | −2n (h + n − a) |

Queda **(c/12 + k + κ − 2) n³ = (c/12 − 2a) n**. *El término central es c/12. El 2 de n³ son las dos sumas n²(n − 1). El 2 que acompaña a h no se pone: lo fija h, que cambia de una cuerda a otra.*

**Por código, exacto.** Un solo lado, estados con vibraciones en tres direcciones:

| Lado | Estados | Fallos |
|---|---:|---:|
| 24 bosones, coste 1 | 35 | 0 |
| 8 bosones + 8 fermiones, coste 1/2 | 50 | 0 |
| 11 bosones + una corriente neutra, coste 1/2, κ = 1 | 59 | 0 |
| *control:* 23 bosones | 35 | 10 |
| *control:* 24 bosones, coste 3/4 | 35 | 28 |
| *control:* 7 + 7 | 50 | 10 |
| *control:* 12 bosones, coste 1/2, sin giro | 35 | 28 |
| *control:* 1 en lugar de 1/n | 35 | 13 |

**La tercera fila enseña algo.** El cierre solo *no* da la lista: ese lado de contenido 12, sin giro propio, cierra igual de bien. **Lo quita el gravitón,** en la línea 20.

## 5. ¿Por qué solo 1 y 1/2? (R15884)

**La cota.** Un estado de carga s pesa al menos s²/2k. Las vibraciones de X que giran x pesan al menos |x|. Media gravitón pesa a justo.

- Con x ≥ 1: a ≥ 1. Como 2a + k + κ = 2, queda a = 1, k = κ = 0, y gira 1.
- Con x ≤ 0: s² ≤ 2ka = k(2 − k − κ) ≤ 1. El 1, solo con k = 1 y κ = 0.

*Cada mitad gira como mucho 1, y las dos suman 2: las dos giran 1.*

| Coste | Nivel (si κ = 0) | Contenido | Giro máximo de una mitad | Qué lo mata |
|---:|---:|---:|---:|---|
| más de 1 | negativo | más de 24 | – | normas positivas (5) |
| **1** | **0** | **24** | **1**, con una vibración de X | – |
| 3/4 | 1/2 | 18 | 0,87 | el gravitón no llega a 2 |
| 2/3 | 2/3 | 16 | 0,94 | lo mismo |
| **1/2** | **1** | **12** | **1** | – |
| 1/2 | 0, con κ = 1 | 12 | 0 | lo mismo, y eso que cierra |
| 1/3 | 4/3 | 8 | 0,94 | lo mismo |
| 1/4 | 3/2 | 6 | 0,87 | lo mismo |
| 0 | 2 | 0 | 0 | lo mismo |
| menos de 0 | más de 2 | negativo | – | normas positivas (5) |

Con κ > 0 el giro máximo baja. *Por parejas:* 18 + 6 da como mucho 1,73; 24 + 18, 1,87. Hace falta 2.

**«Nivel entero» no hace falta.** El encargo lo preguntaba. La prueba usa cualquier nivel real ≥ 0; el 0 y el 1 salen.

## 6. D > 4 (R15885)

*Basta un plano.* La cuenta usa las direcciones 1 y 2, y S²² no existe; los demás planos dan lo mismo por el giro. Para limpiar la lista de campos (sección 2) sí se usan todas las direcciones a la vez.

## 7. Límites

1. Mismo modelo y misma línea que los autores. *No es una revisión de fuera.*
2. El programa comprueba el cierre en estados bajos: nivel hasta 3 con bosones y hasta 2 con fermiones, sin momento a lo ancho. **No comprueba la forma del empujón,** que es a mano.
3. No he rehecho: varios gravitones, simetría mixta (D ≥ 6), la lista entera de campos mixtos de core-repair1 2.2 por su camino, ni la línea 4.
4. La línea 10 la he rehecho en corto, con el polo del gravitón solo.
5. No he abierto fuentes nuevas. Coleman y Mandula, y la cota s²/2k, como resultados conocidos.
6. No he buscado un mundo sin la hipótesis de la sección 3.

## 8. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R15880 | Lines 5 to 21 of step 1, followed as one chain by a second reader of the same line: none fails; 6, 12 and 16 need a stated hypothesis or wording; same nine rows as R15780 | heuristic, by hand |
| R15881 | General form of the push with one oscillator: geometry, own spin current and neutral current; what is invisible at order zero does not return, with the two hands of the graviton needed in D = 4 to separate spin from phase | heuristic, by hand |
| R15882 | Line 6 of step 1 uses that finitely many states of the interior lie below each energy also in the vacuum sector of the surface, which may not be a physical string; weights themselves are read on the circle | heuristic, by hand |
| R15883 | Third derivation of (c/12 + k + kappa - 2) n^3 = (c/12 - 2a) n; whole operator identity checked at low levels for 24 bosons, for 8 + 8 and for 11 bosons with a neutral current; five controls fail | symbolic for the checks, by hand for all n |
| R15884 | Only (cost, level) = (1, 0) and (1/2, 1) let half a graviton spin 1; the level is not assumed to be a whole number | heuristic, by hand |
| R15885 | Closure alone admits a side of content 12, cost 1/2, no own spin and kappa = 1; the graviton removes it. One plane is enough in any D >= 4 | symbolic for the example, heuristic for the rest |

**Dependencias:** R15880 de R15780, R15840, R15502 y R15881 a R15885; R15881 de R15502, R15503, R15504 y R15783; R15882 de R15840; R15883 de R15183; R15884 de R15082 y R15184. Libres: R15886 a R15899.

**Notas propuestas:** R15780: «read as a chain by R15880». R15082: «for all n» es «for all large n».

**Mapa:** ninguna cuerda cambia de estado. Ley, tronco: *vivo*.

## 9. Siguiente paso

Que otro modelo ataque la sección 3. *Pregunta exacta:* ¿hay una superficie con un número finito de estados bajo cada energía en todas las cuerdas físicas, y un número infinito en su propio vacío?
