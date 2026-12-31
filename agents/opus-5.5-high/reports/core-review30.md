**«NO 8» CIERRA COMO CADENA, CON TRES HIPÓTESIS CON NOMBRE: la fila 13 leída antes de romperse la débil, (A0), y las filas y frases del Teorema 1. El Lema 9, {G, G} = 2T, SALE del texto.** *A mano, una pasada; segundo lector de la misma línea.*

- **Eslabón de la ley:** el último, 8 contra 4.
- **Impuesto:** las filas de core-proof @ 64ec7234, con (L) y (M); la fila 13 con la frase de core-shift @ 610441fa; (A0).
- **Deducido:** con F1 a F3, D = 8 es imposible. (E) no hace falta.
- **Seguir o cerrar:** **se cierra.** La página de la sección 4 se puede pegar. (A0) se queda como suposición: *es un paso normal, no un teorema.*

> **Nota del 31 de diciembre de 2026, integración 99.** Registrado como R16140 a R16147. **«No 8 cierra» dice de más.** El paso 3 de la página da por hecho que B siente al gluón (k₃ ≠ 0) y que es uno. Astra, leyendo esa misma página en `core-final` @ d4d6117f, ve que solo está fijada la parte simétrica. *Un segundo intento, 4f1c4a22, no prueba que sea uno solo (Astra). El de [core-final](core-final.md) lo argumenta (R16192, R16193); Astra es favorable a ese paso; el texto se está corrigiendo.* *Los lados 24 + 24 y 12 + 12 caen igual; con 24 + 12, hoy, queda «4 u 8».* Programa repetido, misma salida.

# core-review30: el paso «no 8», entero

## Para el propietario

**La pregunta.** ¿Por qué no puede haber quarks como los nuestros en 8 dimensiones? Había una prueba en trozos. La he rehecho entera, por mi cuenta, antes de leer los últimos trozos.

1. **La cuerda tiene dos lados,** y cada uno es de 24 o de 12. Quedan tres casos.
2. **24 y 24.** Ahí todo gira en números enteros. Un quark gira 1/2. *Fuera.*
3. **12 y 12.** El espacio y sus parejas ocupan 9 de 12, y quedan 3. En ese hueco, el portador del color más barato cuesta 1, y solo hay 1/2 para pagarlo. *Fuera.*
4. **24 y 12.** El color cabe, en el lado de 24. Pero en 8 dimensiones hay que cuadrar una cuenta entre el color y la débil. Los quarks la dejan sin cuadrar.
5. **¿Quién podría pagar?** La cuenta tiene ocho huecos y ocho piezas justas. Repasados todos los campos sin masa, solo uno puede: el campo de dos índices, un pariente del gravitón.
6. **Y ese no puede pagar solo eso.** Si paga la cuenta «color y débil», descuadra la de «color y color», que ya estaba en cero. *Fuera.*

**Qué mejora.** Un paso delicado de la prueba ya no hace falta, y no queda ninguna estimación.

**Qué sigue puesto a mano.** Que a baja energía las cuerdas se comportan como campos corrientes. *Es lo que se supone siempre; no he encontrado una demostración general.*

**Confianza:** *argumento a mano, con una comprobación exacta pequeña. Selecciona el 4; no explica por qué el mundo es así.*

---

*Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R16140 a R16147, propuestas. No reclamo novedad.*

**Orden de trabajo.** Mi [derivación](core-review30-derivation.md) se guardó (7cfe7bf7) antes de abrir core-shift y core-review29. *No era a ciegas del todo:* había leído core-proof, secciones 0 a 4, y las frases del encargo. Programa: [core_review30.py](../scripts/core_review30.py), aritmética exacta, 1 segundo.

## 1. core-shift: el argumento de contar (R16140, R16141)

**Veredicto: se sostiene.** Llegué a la misma tabla por mi cuenta. Le faltan una casilla y una frase; ninguna cambia el resultado.

**La cuenta, sin mirar campo por campo.** Un producto (regla nueva de Y) × (ecuación de Y) debe gastar 8 unidades, y un símbolo tiene 8 huecos. El programa recorre todas las formas de repartir índices, con Y de 0, 1 o 2 índices:

| Índices de Y | Reparto de unidades (con símbolo + sin él) | Qué sería el factor sin símbolo |
|---:|---|---|
| 0 | 8 + 0 | una constante |
| 1 | 7 + 1 | un solo W o C: masa |
| 2, los dos en el símbolo | 6 + 2 | un tr F, cero en SU(2) y SU(3) |
| 2, uno o ninguno en el símbolo | 8 + 0 | la métrica por una constante |

*La última fila es la casilla que faltaba.* Solo vale para la gravedad. Si el símbolo está en la regla nueva, la constante es la energía del vacío, cero en espacio plano. Si está en la ecuación, haría falta un término con símbolo y las 8 unidades que cambie con la métrica. Con todos los índices en el símbolo, no cambia. *(El programa saca dos repartos más, con una métrica unida a los dos índices del símbolo: valen cero.)*

**Las tres preguntas del encargo.**

1. **¿Un término con menos derivadas y un escalar?** No. La cuenta no usa cuántas derivadas tiene la acción: *vale con todas las correcciones de la cuerda a orden más bajo.* Con un escalar encendido, el término es cero en φ = 0. La pendiente del potencial es cero ahí.
2. **¿Un escalar con débil y color a la vez?** No abre nada. Whitehead vale para SU(3) × SU(2) entero y para cualquier representación. *No hace falta F3 en este punto.*
3. **¿B entra dos veces?** No.
   - Cambio de orden más bajo × vértice de un lazo: es el pago conocido, (k₃ tr C² + k₂ tr W²) · α tr C³.
   - Cambio de un lazo × vértice de orden más bajo, α₀ tr C³: exigiría α₀ ≠ 0, y k₃α₀ = 0 a orden más bajo.
   - B aparece multiplicando 6 unidades. Para no romper su propia simetría tienen que ser cerradas, y eso deja solo α tr C³. *Es la frase que faltaba.*

**El único peligro real** es el término φⁱWⁱ tr C³ con φⁱ → φⁱ + λⁱ: pagaría justo. Lo cierra Whitehead. Comprobado con matrices exactas: SU(2) con espín 0 a 3, y SU(3) con 1, 3, 3̄ y 8. *Todo desplazamiento es un cambio de origen, sin excepción.*

**Un control por otro camino, en choques.** Al partir el choque de cinco fuerzas en dos y tres, la parte con mano está en el trozo de cuatro patas. Ahí hay 3 polarizaciones y 3 momentos: 6 vectores para 8 huecos. *El que viaja tiene que poner 2 índices antisimétricos.* Un escalar pone 0; una fuerza o el gravitón, 1; B, 2. Coincide.

**Un cambio en core-shift:** su Lema 0 (R16060) usa Ĝ, es decir, el Lema 9. *No hace falta:* que los campos no se desplacen a orden más bajo ya lo dice (A0).

## 2. ¿Se puede deducir (A0)? (R16142)

**No del todo. Se queda, con nombre.** Tiene dos mitades, y no valen lo mismo.

| Mitad | Estado | Fuente abierta |
|---|---|---|
| (a) a baja energía hay una acción local que da los choques de orden más bajo | **paso normal, no teorema** | Weinberg, [hep-th/9702027](https://arxiv.org/abs/hep-th/9702027): lo llama «folk theorem», «muy probable». Dice que la cuerda lo cumple |
| (b) si la hay, y contiene las fuerzas usuales, sus reglas son las ordinarias, también con las correcciones de la cuerda | **teorema, con condiciones** | Barnich, Brandt, Henneaux, [hep-th/0002245](https://arxiv.org/abs/hep-th/0002245), sección de H⁰: con grupo semisimple, «las transformaciones son estables» |

- *Condiciones de (b):* D > 2, acción regular, sin U(1) que nadie sienta, **sin campo B**. B y las U(1) neutras quedan fuera del teorema: las cubre la tabla, no la fuente.
- *Por qué las filas no dan (a).* Las filas 2, 5, 9 y 12 dan polos que factorizan. Quitarlos deja un polinomio, número de patas a número de patas. Falta probar que esos polinomios, con muchas patas, salen de **una** acción con la simetría entera. Se hace siempre; no lo he visto demostrado con materia, B y gravedad a la vez.
- *Lo más cercano:* Arkani-Hamed, Rodina y Trnka, [1612.02797](https://arxiv.org/abs/1612.02797), en cualquier D: cambiar e por k sin efecto fija el choque de gluones, *solo con el mínimo de derivadas y sin materia*. Y Benincasa y Cachazo, [0705.4305](https://arxiv.org/abs/0705.4305), en D = 4: de cuatro patas sale el álgebra. *De estos dos he leído el resumen y pasajes sueltos.*

**Cuánto se usa de verdad.** Mucho menos de lo que dice (A0): solo choques de hasta cinco patas y hasta 8 unidades. Y el control en choques de la sección 1 no usa ninguna acción. *Pero no cubre la mezcla de una W con un escalar,* y ahí sigue haciendo falta (A0). **No la cambio por otra cosa.**

## 3. ¿Hace falta {G, G} = 2T? No (R16143, R16144)

core-review29 (R16087) lo quitó de 12 + 12. Lo confirmo con un argumento más corto, y sirve igual para 24 + 12:

1. El color no lee el giro propio, así que en un lado de 12 vive en el hueco 12 − 6 − 3 = 3.
2. SU(3) de nivel k ocupa 8k/(k + 3). Nivel 1: 2. Nivel 2: 16/5, no cabe. *Solo nivel 1.*
3. En nivel 1, el triplete pesa 1/3 y **el octete aparece con peso 1**. Un estado sin masa de ese lado pesa 1/2.
4. Por tanto, *ningún estado sin masa de un lado de 12 es un octete.* El vector 6 (interior 0) y los espinores 4, 4̄ (interior 1/8) son neutros.

Con eso, un gluon tiene su octete en el lado de 24, o no existe. **Respuesta a core-review29: sí, basta para 4.3, paso 4.** Lo que cobra B es la norma del estado del gluon, k₃ > 0.

*Una corriente J̄ de color en el lado de 12 no queda excluida.* No importa: es neutra para todo gluon, y no entra en k₃. Tampoco importa el signo: el octete no se parte, así que está en un solo lado y k₃ ≠ 0 en cualquier caso.

**Qué sale del texto:** el Lema 9, su fila en la tabla de la sección 5, y el paso 3 de 4.2. No se usa en 26, ni en 10, ni en 4.1, ni en 4.3.

## 4. La página, lista para pegar (sustituye a 4.2 y 4.3) (R16145)

> **4.2 D = 8: which sides.** By Theorem 1 the sides are 24 or 12.
>
> **24 + 24: out by F1.** On a side of 24, k = 0, so S = 0 and every turn comes from position vibrations: an integer. A quark turns ±1/2. *(Any D. Uses Theorem 1 and row 8.)*
>
> **Colour on a side of 12.** A gluon as the short string reads (e·p)Q^a, Q^a = J₀^a + J̄₀^a, one current per side (Lemma 3 and the tools of Lemma 4). It does not read spin, so on a side of 12 the current commutes with so(6)₁ and lives in the room 12 − 6 − 3 = 3. SU(3) at level k has content 8k/(k + 3) ≤ 3, so k = 1. There a triplet weighs at least 1/3, and an octet at least 1. A massless state of that side weighs 1/2: the vector 6 with interior 0, a spinor 4 or 4̄ (3/8) with interior 1/8, or a scalar with interior 1/2. *So no massless state of a side of 12 is an octet, and 6, 4, 4̄ are colour neutral.*
>
> **12 + 12: out by F3.** A gluon is a vector: 6 × scalar, scalar × 6, 4 × 4 or 4̄ × 4̄. In each case one factor is neutral and the other is not an octet. No gluon would feel another.
>
> **24 + 12 goes on.** The side of 24 has no spinors, and 6 × scalar is not an octet. So a gluon is an octet current of the side of 24 times the vector 6 of the side of 12, and k₃ > 0.
>
> **4.3 D = 8, sides 24 + 12: the sums.** Row 13 is read in the formal symmetric background: W and C on, every other field zero, full spectrum, before weak breaking.
>
> 1. *What is unpaid.* All coloured matter except gluons has a mass with colour unbroken (F3), so its net content is self-conjugate under colour: b = 0. By F2, only quarks carry both forces with that hand: N ≠ 0. The one-loop collision of five forces then fails under e → e + ck by a local term, N tr C³ tr W²/12, and by nothing in tr C³ tr C².
> 2. *What could pay.* S₀ is the lowest-order action and δ₀ the ordinary rules (A0). At one loop the only help is δ₀K₁ + Σ δ₁Y · ∂S₀/∂Y, with K₁ local. The failure has eight units (fields W, C and derivatives) and eight antisymmetric indices: no unit is left for a scalar product.
> 3. *K₁.* Without B it gives contacts, which move the failure between legs, +2 against −3, total zero. A term with φ, a fermion or gravity stays zero, for δ₀ is linear in them. With one B, K₁ = B ∧ Y₆, and Y₆ is closed: Y₆ = α tr C³. Since δ₀B turns by k₃ tr C² + k₂ tr W², it pays (k₃ tr C² + k₂ tr W²) · α tr C³.
> 4. *New rules δ₁Y.* One factor holds the symbol. The other is then: for a scalar, a constant; for a vector, one bare field, a mass term; for B, tr F = 0; for gravity, the vacuum energy, zero in flat space. If S₀ holds the symbol, a B-term α₀ tr C³ would need k₃α₀ = 0, so α₀ = 0. *What is left is a constant shift of scalars, s(ε), against a term φ · W tr C³ in S₀.* Closure of the rules at zero fields and Whitehead's lemma give s(ε) = T(ε)v. Invariance of S₀ turns it into −δ₀(v · ∂S₀/∂φ): again a contact.
> 5. *It cannot be paid.* Only B pays. In tr C³ tr C² nothing was missing, so k₃α = 0. As k₃ > 0, α = 0, and N/12 stays unpaid. **D = 8 falls. ∎**
>
> *No claim is made on where the physical vacuum is.*

### Lo que usa esa página

| Hipótesis | Dónde | Clase |
|---|---|---|
| Teorema 1, y con él filas 1 a 5, 7, 9, 11, 12, (L), (M) | qué lados hay | impuesta |
| fila 8 | quarks, gluones y W son estados de esa cuerda | impuesta |
| fila 6 | b = 0, contar con antipartículas | extrapolada |
| **fila 13, con polos que factorizan y leída antes de romperse la débil, también a un lazo** | 4.3 entero | impuesta |
| **(A0)** | 4.3, pasos 2 a 4 | impuesta; paso normal |
| F1 | 24 + 24 | observada |
| F2 | N ≠ 0 | observada |
| F3 | 12 + 12; b = 0 | observada |

**No usa:** el Lema 9, (E), el signo de ψ, k₂, F4 como número, ni el 1/6. **F4 trabaja fuera de la página:** hace creíble que la cuerda antes de romperse la débil esté cerca de la nuestra.

**¿24 + 24 cae solo con F1?** Sí, en cualquier D, pero no sin nada detrás: pide el Teorema 1 (k = 0) y la fila 8.

## 5. Límites

1. Una pasada, a mano. Quien escribe y quien revisa son el mismo modelo. *Nadie ha leído la página de la sección 4.*
2. **No comprobado:** el Teorema 1, (L) y (M), los lemas 3 y 4 en que se apoya la carga Q; que el fallo de un lazo sea local (R15580), del que solo uso el enunciado; los contactos con las matrices enteras, que el programa mira solo en una dirección neutra de cada fuerza.
3. Queda abierta, como en core-shift, *la cuerda aislada con W pesada a orden más bajo* que ninguna línea lleva a una W sin masa. La fila 13 leída así la deja fuera de la lista; no la refuta.
4. Que B sea uno y que cobre con k₃ ≠ 0: sale de que B y el gravitón son el mismo producto 6 × 6. *A mano; coincide con R15968 y con el signo de core-review20.*
5. El teorema de hep-th/0002245 no cubre B, gravedad ni U(1) neutras. Uso allí la tabla.
6. Ni pytest, ni Lean, ni cuerdas nuevas.

## 6. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R16140 | The counting of core-shift holds: with eight units and one eight-index symbol, a new rule times a field equation leaves a constant, a mass term, a trace of F or the vacuum energy, for fields with 0, 1 or 2 indices and any number of derivatives in the lowest-order action | symbolic, own derivation and exact enumeration (core_review30.py); conditional on (A0); second reader of R16069 |
| R16141 | The two-index field pays only once: its one-loop coupling must be closed, so it is alpha tr C^3, and a lowest-order coupling is excluded by k3 alpha0 = 0; scalars with both weak and colour charge open nothing, by Whitehead for SU(3) x SU(2) | symbolic, by hand; Whitehead checked by exact ranks for SU(2) spins 0 to 3 and for 1, 3, 3bar and 8 of SU(3) |
| R16142 | (A0) is not deduced from the rows: that lowest-order collisions come from one local action is a standard step (Weinberg's folk theorem), while the stability of the ordinary rules for semisimple groups is a theorem that leaves out the two-index field | literature plus reading; a named assumption stays |
| R16143 | In D = 8 no massless state of a side of 12 is a colour octet: the room is 3, only level 1 fits, and there an octet weighs at least 1 against 1/2; this holds for sides 12 + 12 and 24 + 12 | symbolic, by hand; one author; conditional on R15502 and on own spin of level 1 |
| R16144 | {G, G} = 2T is not needed anywhere in the proof of 26, 10 and 4: R16143 replaces it in the colour step, and the payment of the two-index field uses only the norm of the gluon state | symbolic, by reading and by hand; answers R16087 |
| R16145 | VERDICT: the step "no 8" closes in one page for sides 24 + 24, 12 + 12 and 24 + 12, with Theorem 1, rows 6, 8 and 13 (read before weak breaking), (A0), F1, F2 and F3; without (E) and without Lemma 9 | heuristic as a whole; one author; no reader |
| R16146 | Collision control: in the split of five forces into two and three, the handed part needs eight independent vectors and has six, so the exchanged boson must bring two antisymmetric indices; this does not cover the mixing of a W with a scalar | symbolic, by hand |
| R16147 | R16060 rests on {G, G} = 2T and is not needed: (A0) already states that no field shifts at lowest order | by reading |

**Dependencias:** R16140 de R15580; R16141 de R16061 y R16140; R16142 de R16070; R16143 de R15502 y R15940; R16144 de R16143 y R15968; R16145 de R16140 a R16144, R15963, R15968 y R16065; R16146 de R15582; R16147 de R16060. Libres: R16148 a R16159.

**Mapa:** ninguna cuerda cambia de estado. Ley, tronco: *vivo*; «no 8», condicional con hipótesis dichas.

## 7. Siguiente paso

Pegar la sección 4 en la edición final de core-proof, quitar el Lema 9 y (E), y añadir (A0) y la frase de la fila 13 a su lista. *Después, que otro modelo lea esa página, empezando por el paso 4 de 4.3.*
