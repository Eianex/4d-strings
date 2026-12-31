**SALE «4», CON 11 FILAS Y 8 SUPOSICIONES, PERO NO CON EL TEXTO 2e89b202 A LA LETRA: DOS LÍNEAS NO SIGUEN COMO ESTÁN.** (1) **Lema 7:** le falta un término, y su segunda cuenta es falsa para algunas densidades que el propio texto admite. *Es el quinto uso callado; se arregla con una elección, sin suposición nueva; sigue abierto en la pasada 18.* (2) **Lema 2, F:** pide que la familia de cada campo de unión sea finita, y la lista no lo dice. *Eso no lo vi en frío: lo vieron core-seen y Astra, y la pasada 18 ya lo pone y lo cuenta: 31 frases, no 30.* **Con los dos arreglos no encuentro ninguna línea que caiga: 4, con 11 y 8.** *A mano, un lector del mismo modelo que el autor; el Lema 7, por programa exacto. No es una certificación.*

> **Nota del 31 de diciembre de 2026, integración 103.** Registrado como R16808 a R16813. R16812 queda con un límite: F2 y F3 no caben juntas en un mismo fondo con la débil sin romper (R16928, R16930).

- **Eslabón de la ley:** todos, 26 → 10 → 4. **Decisión en 4D que cambia:** core-final no se puede dar a otro modelo sin arreglar antes el Lema 7.
- **Impuesto:** la sección 0 de 2e89b202 y las palabras exactas de su sección 5.
- **Deducido:** qué líneas siguen, y el arreglo de las que no.
- **Seguir o cerrar:** se cierra la lectura, con siete correcciones (sección 3). *Se reabre si alguien no acepta la elección del Lema 7.*

# core-review39: lectura en frío del texto entero

## Media página, por pasos

1. **La pregunta.** En un día entraron siete arreglos de muchas manos. ¿Sigue saliendo el 4?
2. **Lo que aguanta.** He vuelto a hacer la lista de piezas pequeñas de la que salen el 24 y el 12, el giro del gravitón y las cuentas de ocho dimensiones. Coinciden.
3. **Lo que no.** La prueba dice «coste» y «sitio» como si cada cuerda tuviera un solo valor. Pero la energía de la cuerda se puede repartir a lo largo de ella de varias maneras, todas con la misma suma. *Según el reparto, coste y sitio cambian un poco.* El texto lo admite en un sitio y lo olvida en otro.
4. **Qué pasaría.** Con un reparto raro, la cuerda de siempre tendría sitio 27 y coste 9/8, en vez de 24 y 1. La primera cuenta cuadra: 24 × 9/8 = 27. La segunda, no: sale 5/2 y debía salir 2.
5. **El arreglo.** Siempre hay un reparto en el que ese añadido no está. Se elige ese, y vuelven el 24 y el 1. *No hay que suponer nada nuevo; hay que decirlo.*
6. **El resto** son citas y líneas cortas que faltan.

*Selecciona el 4; no explica por qué el mundo es así.*

*Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R16808 a R16813, propuestas. Notas en frío, subidas en 646618d9 antes de abrir ningún otro informe: [core-review39-notes](core-review39-notes.md). Después, core-review32, 34, 36, 37 y 38, core-real8, core-exists3, core-seen @ 99e7a7af y la cabecera de core-opening. Mientras leía salió la pasada 18 (f7eb22dc); de ella solo he leído el Lema 2, los Lemas 6 a 8 y «The finite family». Programas de segundos: [core_review39_l7.py](../scripts/core_review39_l7.py) y [core_review39.py](../scripts/core_review39.py). No reclamo novedad.*

## 1. El Lema 7 (R16809)

**Qué usa sin decirlo.** Que [Lₘ, Uₙ] = −nUₘ₊ₙ, *sin un número suelto*. Un giro impide ese número en una corriente con índice; U no lleva índice. S tampoco lo lleva en D = 4.

**Por qué el número puede estar.** V no es único (core-seen, R16783): T + λ∂j sirve igual que T. En modos, Lₙ + iλnjₙ. Entonces el primer término de Q deja una U:

> (1/n)(α₋ₙ · iλnjₙ) = iλ α₋ₙjₙ, luego Lₙ → Lₙ + iλnjₙ equivale a U → U + λj.

La tabla del Lema 7 suma los cuadrados de los dos, y se deja el producto cruzado. *Para dos piezas del mismo j no vale:* (λ + u)² no es λ² + u².

**Programa, exacto.** Dos direcciones y una corriente j; U = uj; n = 1 a 4:

| λ | u | lo que falta en la tabla |
|---:|---:|---|
| 0 | 1/2 | nada |
| 1/2 | 0 | nada |
| 1/2 | −1/2 | −2λu n³ = +n³/2 |
| 1/2 | 1/3 | −2λu n³ = −n³/3 |

**Lo que rompe.** Toma una cuerda con a = 1, c = 24, k = κ = 0. Con T′ = T + λ∂j sale:
1. c′ = 24 + 12λ² y a′ = 1 + λ²/2. La primera cuenta sigue: c′ = 24a′.
2. U′ = −λj, luego κ′ = λ².
3. 2a′ + κ′ = 2 + 2λ², y el lema dice 2.

*La misma cuerda, y el Teorema 1 falla con esa T′.* core-seen dice que el cambio de c «no engaña a la ley», porque L7 ya lleva U. **Es justo lo contrario mientras falte el cruce.** Y el paso F de la pasada 18 escribe que T + λ∂j «serve as well».

**El arreglo, palabras exactas, al principio del Lema 7:**

> *"The currents S and U of this side are finitely many and have positive level (4, 5). [Lₘ, Jₙ] may hold a number, iλₐm² for m + n = 0, only for currents without index. Then Lₙ = L⁰ₙ + iΣ λₐ n Jᵃₙ, with the index raised by the level, where L⁰ has no such number; it closes Virasoro, with c⁰ ≥ 0. Q does not change: its first term takes L⁰, and U becomes U⁰ = U + ΣλₐJᵃ. From here on c, a, k, κ are those of L⁰, S and U⁰."*

- *Usa solo 4 y 5.* No cambia Q, ni la cuerda, ni la V de L2.
- L8 y el Teorema 2 necesitan lo mismo: a ≥ s²/2k y «S ocupa d/2» piden que S no lleve número con L.
- Con esta L⁰ la tabla es exacta en los cinco casos del programa.

## 2. La tabla, línea a línea, sobre 2e89b202

| Línea | Veredicto | Por qué |
|---|---|---|
| Lo que ya contienen las filas; L1 | sigue | |
| L2, densidades | **sigue con arreglo** | que T − T_X conmute con ∂X *punto a punto* no está dicho; C2 |
| L2 A | sigue para un anillo; *Astra pidió más para productos* | arreglo de Astra en la pasada 18, que no he atacado a fondo |
| L2 B, D, E, G | siguen | E deja abierta la elección de V: no fija c |
| L2 C | sigue | rehecho. No hace falta nᵐ⁺¹j = 0: solo se usa el peso de nᵐh y nᵐg |
| L2 F | **no sigue como está** | falta «familia finita», y las tallas de un lado pueden no ser reales (core-seen, Astra). *En frío la di por buena* |
| L3, regla blanda | siguen | |
| L10 | sigue | |
| L4 | sigue con arreglo | (T) en el corchete; «por la norma» sobra; C4, C5 |
| s = 2 | sigue | no usa L2 F: no hay círculo. Falta citar (T) |
| L5 con (T) | sigue | traza, i, potencias y signo de α rehechos |
| L6 | sigue con arreglo | la lista está completa; falta nombrar los pares semienteros, C3 |
| **L7** | **no sigue para toda T admitida; sigue con C1** | sección 1 |
| L8, Teorema 2 | siguen con C1 | |
| 4.1, 4.2 | siguen | (T) en 4.2 |
| 4.3, pasos 1 a 7 | siguen | en el 1, C6 |

**El orden de A a G.** A no usa nada de C. (W₀) basta en B y C, y no llega a F: allí manda (O). El −2 no entra en el Lema 2. El crecimiento está dicho donde se usa, en A.

**La lista de campos con la (O) nueva (R16811).** Todos los K con h − b entero y peso total 1, 2 y 3:

| Orden | Lo que queda | ¿Coincide? |
|---|---|---|
| menor que ε⁰ | (1, 0) y (0, 1), sin verse | sí. Los pesos no enteros caen |
| ε⁰, sin verse | (1, 1); ∂X·(0, 1) y ∂̄X·(1, 0); ∂C | sí. **(3/2, 1/2), (1/2, 3/2) y ∂X·(1/2, 1/2) caen, y el texto no los nombra** |
| ε | S, U, R y espejos; C de giro +2, que cae en el paso 3 | sí |

**Las cuentas de 4.3, paso 3.** La entrada (v, g) pide tres o cuatro X en peso 3, y caben dos; en peso 2 le falta un momento; en peso 1 es impar en X^v. *Coincide.*

## 3. Las correcciones

| | Dónde | Qué poner |
|---|---|---|
| **C1** | L7 | el párrafo de la sección 1. **Es la única que cambia una deducción. Sigue sin estar en f7eb22dc** |
| C2 | L2, antes de D | "[T_r(x), ∂Xⁱ(y)] = Σ δ⁽ˡ⁾(x − y)O_l, O_l of weight 2 − l. ∫T_r commutes with ∂X: O₀ = 0. ∫∂X commutes with the densities (3): O₁′ = 0, so O₁ = 0 (D). O₂ is a number with an index: zero (9)." *Tampoco está en f7eb22dc* |
| C3 | L6, paso 4 | "(3/2, 1/2), (1/2, 3/2) and ∂X·(1/2, 1/2): K₀₀ = 0 or Kₙ₀ = 0 spreads with Lₘ and L̄ₘ to all whole modes, for h, b ≠ 1." |
| C4 | L4 | en lugar de «by the norm»: "Cₙ = 0 for n ≠ 0 gives mC₀ = [Lₘ, C₋ₘ] = 0." Así L4 no gasta 5 ni (R) |
| C5 | corchetes | (T) en L2 A, L4, L6, 4.2, s = 2 y Teorema 1. *Vista también por core-seen; ya puesta en f7eb22dc, salvo en s = 2* |
| C6 | 4.3, paso 1 | "A mass pairs one hand with the conjugate of the other, so the net content is the same before and after weak breaking." Hoy está afirmado en la sección 5, sin razón |
| C7 | sección 5 | (R): también caen L2 F y 4.2. (J): también L2 D. (O): V_ε se toma ya sin su ε^(−1/2) |

## 4. Usos callados (R16810)

| | Quién lo ve | ¿Pide algo nuevo? |
|---|---|---|
| (T) en L2 A, L4, L6, 4.2, s = 2 | aquí en frío (menos L2 A y 4.2), y core-seen | no; está contada |
| Familia finita en L2 F | core-seen, Astra; **yo no** | sí: una frase, 31 |
| **Sin número entre L y U en L7** | **aquí, al comparar** | no: una elección |
| Separar X punto a punto en L2 | aquí, en frío | no: filas 3 y 9 |

## 5. Tres mundos (R16812)

| Mundo | Qué lo quita, exactamente |
|---|---|
| Supercuerda de D = 10, tipo II | **fila 8:** no tiene gluones. Pasa el Teorema 1, 12 y 12 |
| Supercuerda de D = 10, heterótica | **F2,** por 4.1: el (3, 2) y el (3̄, 2) giran igual y la débil siente a los dos. *También F3: SU(3) no es una fuerza entera sin romper.* Pasa el Teorema 2 y toca el tope |
| D = 8 reales de core-real8, cuerdas A y D | **F3.** Donde hay dobletes netos hay tripletes netos: b·k₂ = 12N, con b de 12 a 36. Esos tripletes no pueden pesar con el color sin romper |
| D = 8 reales, B, C y E | **F2.** N = 0: o no hay quark con esa mano, o su conjugado gira igual |
| Cuerda A recortada a lo neutro bajo un Z₆ de sus cargas, (3,2) + 2 (3̄,1) + 2 (1,2) (R16531) | **solo la fila 13,** con (U) y (A0). *No es una cuerda entera* |

*En las cinco cuerdas reales, el 8 se va con un hecho, sin (U) ni (A0). La fila 13 hace falta para quitar listas que cumplen F2 y F3, y ninguna de esas cinco lo hace.* Vale para parejas hechas con raíces, que son las recorridas. *Hay un caso más, B con una débil que junta dos SU(2) (R16443):* color equilibrado y neto 4 (3,2) + (3̄,3). También lo quita F2, porque la débil siente al (3̄,3), que tiene color y gira igual.

**M50-26, palabras que no cumple o no se sabe:**
1. *Fila 2,* que el primer término aproxime un mundo con nuestra fuerza: no se sabe.
2. *Fila 3:* solo a orden más bajo.
3. *Hechos:* F3 falla con v apagado; F2 y las cargas se leen con v apagado. No hay un punto con todos.
4. *Sin comprobar en ella:* (A0), que D = 4 no usa; (T2) y la familia finita, que entraron después; la unión entera del lado de 12 con giro. *Para la familia finita no espero problema:* allí L₀ es diagonal y V = 0.

## 6. Comparación con las lecturas anteriores

- **core-review32 y 34** rehicieron L7 y lo dieron por bueno. Core-review34 escribe «the crossed terms of L and U cancel»: *eso es cierto solo sin el número.* Entonces nadie había visto que V no es única.
- **core-review37:** misma fórmula para los enteros, e^(2πi(h − b)) = 1. Dice que de (T) se usa solo la parte vieja; core-seen y yo decimos que L4 usa la nueva: L3 habla de choques, y L4 la aplica a uniones.
- **core-review38:** misma cuenta del logaritmo. Su aviso A2, definir m con h y g, está puesto.
- **core-review36** lee una versión retirada; no toca este texto.
- **Mis fallos en frío:** la familia finita y las tallas no reales de F. El hueco de L7 *tampoco* está en mis notas: salió al leer T + λ∂j en core-seen y volver a mirar.

## 7. Límites

1. Mismo modelo que el autor. Coincidir con él vale poco.
2. A mano, salvo L7 y el cierre de la lista de campos. El programa de L7 prueba una corriente y S = 0; el caso de S en D = 4 y varias corrientes, a mano.
3. No he rehecho la forma de 𝒢, ni todas las clases de δ₁, ni juzgado si las ocho suposiciones son ciertas.
4. La pasada 18, solo en parte: A y F nuevos los he leído, no atacado.
5. Ejecutados: mis dos programas, los cinco core_final_*.py de 2e89b202, que pasan, y `ruff`. Ni pytest ni Lean.

## 8. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R16808 | Cold reading of core-final @ 2e89b202 by a reader of the author's model: D = 4 with 11 rows and eight named assumptions follows after two repairs, a choice of T in Lemma 7 and the finite family of Lemma 2 F (31 sentences, already in f7eb22dc); no other line fails | heuristic, by hand |
| R16809 | Lemma 7 of core-final needs [L_m, U_n] without a central number; with T + lambda dj, which the text allows, its table misses 2 lambda u n^3 and 2a + k + kappa = 2 fails; absorbing the number into U gives back both equations with no new assumption | symbolic by hand; exact for one current in core_review39_l7.py; amends R16783 |
| R16810 | The densities of the remainder commute with dX point by point, not only as integrals, by weights, conservation of momentum and rotations; Lemma 2 used it without saying so | symbolic, by hand, unread |
| R16811 | With whole h - b and total weight up to 3 the field list of Lemmas 4 and 6 is complete; the half-integer pairs of weight 2 vanish and must be named | exact closure of modes in core_review39.py; the reading of the flight by hand; supports R16241 |
| R16812 | The five real D = 8 strings of core-real8 are removed by F2 or F3 for every colour and weak pair made of roots; row 13 with (U) and (A0) is needed only for truncated lists | symbolic, from the exact table of R16382 |
| R16813 | In Lemma 4 the pair C, Cbar vanishes from its non-zero modes alone, with no use of norm or adjoint | symbolic, by hand |

**Dependencias:** R16808 de R16180, R16809 a R16811 y R16784; R16809 de R16783; R16811 de R16241; R16812 de R16382, R16443 y R16531. Libres: R16814 a R16827.

**Mapa:** ninguna cuerda cambia de estado. Ley, tronco: *vivo*.

## 9. Siguiente paso

Poner C1 y C2 en core-final, y solo entonces dar el texto a otro modelo. *Pregunta exacta para Astra:* ¿basta quitar el número entre L y las corrientes al empezar el Lema 7, o hay que fijar V ya en el Lema 2?
