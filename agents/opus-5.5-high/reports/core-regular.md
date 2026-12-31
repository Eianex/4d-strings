**Decisión en 4D que cambia: la condición 2 pierde su cláusula del tirón regular. No hay que ponerla: sale de la relatividad de los choques (9), y se cumple en sectores sin girar y girados.**

- **Eslabón de la ley:** 26 y 10, por los lados de 24 y de 12 (paso 1).
- **Impuesto:** nada nuevo. Se usan la 2 (solo polos), la 3 (D ≥ 4), la 4 (pocos estados por masa), la 5 y la 9, que ya estaban.
- **Deducido, a mano:** el acoplo de una cuerda blanda con dos pesadas de igual masa es un polinomio en q, con el mismo primer término en todas las direcciones.
- **Seguir o cerrar:** se cierra. Falta un lector de la sección 2, a ser posible Astra.

# core-regular: ¿cumplen las cuerdas de verdad el tirón regular?

## Una página para el propietario

**La pregunta.** La ley pedía algo que nadie había comprobado: cuando una cuerda ligera se vuelve muy floja, su tirón sobre una pesada tiende a *un* valor, venga de donde venga. Si las cuerdas reales no lo cumplieran, la ley no hablaría de nada.

**Respuesta.** *Lo cumplen. Y además no hacía falta pedirlo.*

**Paso 1. Qué podría ir mal.** Que el tirón llevara una división por algo que se hace cero. Entonces dependería del camino.

**Paso 2. No hay por qué dividir.** Llamo p al empuje de la pesada y q al de la floja. Los únicos números sin orientación son tres:

> p × p = −masa² (fijo)  q × q = 0 (la floja no pesa)  p × q = 0 (la pesada sigue pesando lo mismo)

*Ninguno es pequeño sin ser ya cero.* No queda nada por lo que dividir.

**Paso 3. Todas las direcciones son la misma.** Con 4 dimensiones o más, un giro de la relatividad lleva cualquier q a cualquier otra, también a una más floja. Al aflojar, cada pieza del tirón se multiplica por t⁰, t¹, t²… *Nunca por 1/t.*

**Paso 4. Qué sobrevive.** Solo t⁰, que no mira el giro de la pesada: el tirón según el momento. La pieza t¹ es la que lee el giro.

**Paso 5. En las cuerdas.** Lo he hecho con una pesada de la cuerda de 26 y con otra del lado de 10. Salen polinomios. En las cuerdas giradas, la torsión solo pone *un número delante*: q vive en las direcciones grandes, que no se tuercen.

**Qué cambia.** Siguen siendo 12 condiciones, con un trozo menos impuesto. *No explica el 4 ni el 1/6.*

**Confianza:** *argumento a mano, un autor, sin revisar; ejemplos comprobados por código. En 4 dimensiones coincide con una fórmula publicada en 2017.*

---

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R15860 a R15868, propuestas. Programa: [core_regular.py](../scripts/core_regular.py), seis segundos, fracciones exactas; salida: [core_regular.txt](../data/core_regular.txt). Base: [core-repair1](core-repair1.md), [core-law](core-law.md) (dc762bb5), core-rows @ 7fbace2e, core-review25 @ 6f47b755. No reclamo novedad.

**Notación.** Entran dos cuerdas de masa M ≠ 0, con momentos p y p + q, y una sin masa con q ≠ 0, compleja. ρ = giros de las dos pesadas juntos. E = polarización de la blanda; e = vector, e² = e·q = 0. t = factor que afloja q.

## 1. La cláusula, y quién la usa (R15860)

**En una línea.** *V(q, E) = V₀(E) + O(q), con la misma V₀ para toda dirección compleja de q.*

| Línea de core-rows | Qué usa | ¿Cláusula? |
|---:|---|---|
| **10**, T′ = 0 (core-repair1, 4) | 1a: V₀ = (e·p)ʲ G. 1b: la simetría mixta no tira. 2: los fermiones no entran. 3: el residuo es un polinomio | **sí, entera** |
| **7**, tirón (ε·p)² | el valor a orden cero | sí, para el gravitón |
| **9**, lee J + T′ | *también el orden siguiente.* La cláusula solo prometía V₀ | sí, y pedía más de lo escrito |
| 5, 6, 8 y 11 a 17 | potencias de ε = p⁺ en la unión, y sus productos de campos (12) | no |

*La sección 2 da el polinomio entero, así que cubre también la línea 9.*

## 2. Se deduce de la 9 (R15861)

**Teorema.** *D ≥ 4, M ≠ 0, giros finitos, y covarianza relativista para q compleja no nula. Entonces V(tq) es un polinomio en t, y su término constante es (e·p)ʲ G, con G ciega al giro. G solo puede no ser cero si la blanda es un tensor simétrico de j filas (o un escalar).*

**Prueba.**

1. **Llevar la segunda pesada a p.** Uso dos reflexiones, en p y en 2p + q. Como (2p + q)² = 4p², el cambio es *polinómico en q*. Sobre v ⊥ p: v → v − (q·v)(2p + q)/(2p²). Respeta la covarianza. Ahora V es un vector de ρ, una representación finita de SO(D − 1).
2. **Una sola órbita.** En reposo q es un vector nulo de C^(D−1). Con D − 1 ≥ 3, SO(D − 1) compleja lleva cualquiera de ellos a cualquier otro. *También q a tq,* con un empujón B_t. Luego V queda fijada por su valor en un solo q.
3. **Lo que deja fijos p y q** son giros SO(D − 3) y «traslaciones» N, que hacen e → e + βq. Con giro finito, E no nota N. Entonces V(q, E) está en ρᴺ, los vectores de ρ que N no mueve.
4. **Pesos.** En cada pieza irreducible de ρ, con filas (m₁, m₂, …), ρᴺ es la parte de peso máximo: B_t la multiplica por t^(m₁), y bajo SO(D − 3) lleva las filas (m₂, …). **m₁ ≥ |m₂| ≥ 0:** nunca 1/t. En D = 4 es más simple: m₁ = ℓ ≥ 0.
5. **Lo que lleva E.** Partido en e⁰ = −e·p/M (con M = p⁰) y su parte a lo ancho, B_t no la cambia. Si la parte a lo ancho tiene primera fila a₁, entonces m₁ ≥ a₁.
6. **Orden cero:** m₁ = 0. Pide la pieza sin giro de ρ y a₁ = 0. Un tensor de filas (s₁, s₂, …) se parte con s₁ ≥ a₁ ≥ |s₂|. *Con dos filas, a₁ ≥ 1 y no hay orden cero.* Con una fila queda (e·p)ʲ G. ∎

**Lo que se gana, sin suponer regularidad:**

| Antes | Ahora |
|---|---|
| 1a, R15508: (e·p)ʲ G | punto 6 |
| 1b, R15509: la mixta no tira | s₂ ≥ 1 ⇒ V = O(q^(s₂)). *No hacen falta t, λ ni «sin duales altos»* |
| 2, R15510: los fermiones no entran | m₁ ≥ 1/2: cada vértice lleva al menos √t, y t·A → 0 |
| La fase y el giro de core-repair1, 2.3 | son las dos piezas con m₁ = 1: q·W y q∧e·S |

**Qué usa de la lista.** 9: covarianza. 2: solo polos, para que valga con q compleja. 4 y 5: giros finitos, sin infinitas componentes. 3: D ≥ 4. **No salen de aquí la 11 ni la 12,** y no hacen falta. *Es verdad que no se deduce de la 12, como dice core-repair1; se deduce de la 9.*

**Dónde podría fallar.** En q compleja: con q real y masas iguales solo hay q = 0. *Usar los choques en momentos complejos ya lo hacía core-repair1, 1a y 1b.* Se lee así: a orden más bajo el choque es una función de los momentos con solo polos; una igualdad que vale para los giros reales vale entonces para los complejos; y el residuo de cada polo se parte en acoplos donde cada partícula se transforma como partícula. Sin esa última lectura el teorema no arranca.

**Contra lo conocido.** En D = 4, [arXiv:1709.04891](https://arxiv.org/abs/1709.04891), ecuación 4.12, da todas las posibilidades con masas iguales: Σ gᵢ x^(h+i) λ^(2i) ε^(S₁+S₂−i), con i ≥ 0. Al aflojar q, x no cambia y λ² va con t: *los mismos pesos, tⁱ.* He leído el apartado 4.2.

**Dónde NO vale.** Con D = 3 el cono son dos rectas y la órbita se parte. Con M = 0 el argumento no sirve. Con masas distintas p·q ≠ 0 y no existe q → 0. *El paso 1 no usa ninguno de los tres aquí.*

## 3. Las cuerdas, por vértices (R15862, R15863)

**Argumento general, sin girar y giradas.** Un estado es (vibraciones de X y ψ) × (interior). A tres puntos, el acoplo se parte igual:

- **Parte grande.** Cada contracción da η o un momento, dividido por una distancia en la superficie. En la capa de masa todas las distancias se cancelan. Queda un polinomio en momentos, de grado limitado por los niveles.
- **Interior.** Un número C₁₂₃. *Los campos de torsión, las cargas internas y las sumas sobre instantones de superficie viven aquí.* No saben de q, porque q va por las direcciones grandes y éstas no se tuercen (3 y 4).

Los factores de los campos de giro y del cambio de cuadro son invariantes constantes o llevan un momento más: siguen siendo polinomios. *Esto usa la superficie vista por todos los observadores. La sección 2 no.*

**Lado de 24, primer nivel masivo, ζ_μν α₋₁α₋₁, a mano:**

    L = e·p [2 tr ζ₁ζ₂ − 4 qζ₂ζ₁q + (qζ₁q)(qζ₂q)]
        + 4 (eζ₁ζ₂q − eζ₂ζ₁q) − 2 (qζ₂q)(eζ₁q) + 2 (eζ₂q)(qζ₁q)

**Lado de 12, tres formas A ψψψ:** R = e·p (A₁·A₂) + q∧e·S, y nada más.

La cuerda cerrada es L × L̃ (bosónica) o L × R (heterótica). V₀ = 4 (e·p)² tr ζ₁ζ₂ tr ζ̃₁ζ̃₂, o 2 (e·p)² tr ζ₁ζ₂ (A₁·A₂). *Es el tirón igual para todas, y no mira el giro.* El orden siguiente lee S_izq + S_der.

**Control por código,** D = 4, 5, 6 y 10, seis direcciones complejas en cada una: la suma de contracciones coincide con la fórmula; e = q da cero; es polinomio en t, y todas las direcciones dan el mismo valor en t = 0. Ningún fallo. *Los pesos:* en siete potencias de vectores, ningún vector fijo por N tiene peso negativo, aunque fuera de ahí sí los hay.

**Cuerdas giradas (R15863).**

| Caso | Acoplo |
|---|---|
| Pesada girada, su antipartícula y gravitón | el interior es la norma del estado: 1. Igual que sin girar |
| Blanda girada, dos pesadas de sectores que cierran | constante de los campos de torsión × polinomio |
| Qué son las blandas giradas | la cláusula habla de *todas* las sin masa. Suelen ser escalares y materia: pesan como j = 0 o como fermión. *Si alguna fuera un fotón o un gravitino, vale igual* |

**M50-26:** su única casilla «sin mirar» queda cubierta por este argumento, no por un cálculo de sus acoplos.

## 4. Los casos delicados (R15864)

| | ¿Rompe algo? | Por qué |
|---|---|---|
| **a.** Masas iguales por dentro, polos 1/(p·q) | no | son de la línea interior de *cuatro* cuerdas. En tres, p·q = 0 exacto y no hay línea interior. Si varias pesadas pesan lo mismo, G es una matriz. *Hay que decir «las tres en su capa de masa, y las pesadas de igual masa»* |
| **b.** Campo B | no | en D ≥ 5 tiene dos filas: O(q). En D = 4 su estado es un escalar; la relatividad le permitiría un G, y en las cuerdas sale (e₊·p)(e₋·p) − (e₋·p)(e₊·p) = 0. Lo que paga las cuentas de cargas es de un lazo y no toca este acoplo. *Una cuerda enrollada en una dirección grande sí tiraría de B a orden cero, pero no es una partícula y la 3 no la tiene* |
| **c.** Potencias de q⁺ | no | en el cono de luz e⁻ = e_⊥·q_⊥/q⁺, y e·p = e_⊥·p_⊥ − p⁺ e_⊥·q_⊥/q⁺ *depende de la dirección si se fija e_⊥.* Es la etiqueta, no el tirón. **«V₀ común» quiere decir común como función de e·p** |
| **d.** Campos R-R y autoduales, 12 + 12 | no | el vértice lleva la intensidad F = q∧C: es O(q) en C. Contado con estados, C₄ autodual tiene cuatro filas y cae por el punto 6 de la sección 2. Un escalar R-R también sale O(q) en las cuerdas |

*Sobre «sin duales altos»:* hacía falta porque se hablaba de tensores. Un mismo estado escrito con el tensor dual trae divisiones que no son físicas. **Hablando de estados, la frase sobra.**

## 5. Texto propuesto

*No he tocado core-law. Propongo esperar a un lector de la sección 2.*

**Condición 2, «Dicho exacto»:**

> orden más bajo, también por dentro; los choques, a ese orden, *son funciones de los momentos que* solo tienen polos

**Debajo de la tabla,** en lugar de «La frase nueva de la 2 se pone, no se deduce de la 12»:

> **El tirón regular ya no se pone: se deduce (R15861, a mano).** Con las tres cuerdas en su capa de masa, las dos pesadas de igual masa no nula y D ≥ 4, el acoplo de una cuerda sin masa es un polinomio en su momento q. Su primer término es el mismo en todas las direcciones complejas: (e·p)ʲ por una matriz que no mira el giro, y cero para simetría mixta y fermiones. Sale de la 9, leída también en momentos complejos, con la 2, la 3, la 4 y la 5. No sale de la 12.

**Si el lector no acepta la lectura compleja,** la frase se queda en la 2, mejor dicha:

> con las tres cuerdas en su capa de masa y las dos pesadas de igual masa, el acoplo es un polinomio en q al aflojar la que no pesa

*Las cuerdas conocidas la cumplen, por la sección 3.*

**Cuenta.** 12 filas, 9 impuestas y 3 extrapoladas, igual. *Un trozo impuesto menos.* Compensa el que core-review25 añadía a la fila 11.

**1.5, M50-26, «Sin mirar»:** «*el tirón regular se cumple por argumento general (R15861, R15863); no se han calculado sus acoplos*».

## 6. Límites

1. Un autor, a mano. La sección 2 no tiene lector. *La atacaría en la lectura con q compleja.*
2. Orden más bajo. A un lazo hay logaritmos de q, y nada de esto vale tal cual.
3. El argumento por vértices supone interior con energías separadas (4) y direcciones grandes sin torsión (3 y 4).
4. Calculado: un estado pesado por lado. No he calculado ningún acoplo girado, ni R-R, ni los de M50-26.
5. El programa comprueba ejemplos y pesos pequeños, con vectores; *no los espinores ni el teorema.*
6. No he revisado el resto de core-repair1. Que J lea el giro entero sigue viniendo de R15241.
7. Ejecutado: `core_regular.py` y `ruff` sobre él. Ni pytest ni Lean.

## 7. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R15860 | In step 1 the regular-coupling clause of condition 2 is used in the exclusion of a second spin (line 10) and in the leading pull (line 7); the line that reads the spin needs the next order as well, which the clause did not promise | heuristic, by reading |
| R15861 | For D >= 4 and two massive legs of equal mass and finite spin, Lorentz covariance on complex on-shell momenta makes the coupling to a massless particle a polynomial in its momentum q: under q -> tq the pieces scale as t^m1 with m1 >= 0 the first row of a spin representation; the constant term is (e.p)^j times a spin-blind matrix, and vanishes for mixed symmetry and for fermions. The clause of condition 2 follows from condition 9 with 2, 3, 4, 5 | symbolic, by hand; D = 4 agrees with arXiv:1709.04891, eq. 4.12; small weights by code |
| R15862 | Exact coupling of a graviton to the first massive symmetric tensor on a side of 24 and to the massive three-form on a side of 12: polynomials, gauge invariant, common leading term 2 (e.p) tr z1z2 and (e.p) A1.A2 | symbolic, by hand; D = 4, 5, 6, 10 by code |
| R15863 | In turned sectors the twist fields multiply the coupling by a number independent of q, since q lies along untwisted large directions; the clause holds there for all massless strings | symbolic, by hand; no twisted coupling computed |
| R15864 | Delicate cases: poles 1/(p.q) belong to four strings; B and R-R fields couple at order q; inverse powers of q+ come from the light-cone polarisation label; "without high duals" is not needed if one speaks of states | symbolic, by hand |
| R15868 | VERDICT: condition 2 can lose the clause; 12 rows stay, 9 imposed and 3 extrapolated, with one imposed piece less, pending a reader of R15861 | heuristic |

**Dependencias:** R15861 de ninguna; R15863 de R15500; R15868 de R15860 a R15864 y R15200. Libres: R15865 a R15867 y R15869 a R15879.

**Enmiendas propuestas.** R15508, R15509 y R15510: «la hipótesis de regularidad sale de R15861». R15506: igual. R15464: añadir el texto de la sección 5 sobre M50-26.

**Mapa:** ninguna cuerda cambia de estado. Ley, tronco: *vivo*.

## 8. Siguiente paso

Que Astra lea la sección 2, puntos 2 a 5, y el párrafo «Dónde podría fallar». *Nada más aquí.*
