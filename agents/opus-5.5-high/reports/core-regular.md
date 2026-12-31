**Decisión en 4D que cambia: en la condición 2, la cláusula del tirón regular se CAMBIA por otra más débil, que no habla de q = 0. Sigue siendo algo impuesto. Las cuerdas, miradas por sus vértices, cumplen las dos en sectores sin girar y girados.**

- **Eslabón de la ley:** 26 y 10, por los lados de 24 y de 12 (paso 1).
- **Impuesto:** *en cada polo complejo genérico, el choque se parte en vértices entre partículas físicas, covariantes bajo los giros complejos.* Además, lo que ya estaba: 2, 3, 4, 5 y 9.
- **Deducido, a mano:** con eso, al aflojar q nada crece y el primer término es el mismo en todas las direcciones. *No sale de la 9 real sola.*
- **Seguir o cerrar:** se cierra. Astra ha leído la sección 2, puntos 2 a 5, y la lectura compleja: favorable al argumento, con correcciones ya puestas. *Nada más del informe.*

# core-regular: ¿cumplen las cuerdas de verdad el tirón regular?

## Una página para el propietario

**La pregunta.** La ley pedía algo que nadie había comprobado: cuando una cuerda ligera se vuelve muy floja, su tirón sobre una pesada tiende a *un* valor, venga de donde venga. Si las cuerdas reales no lo cumplieran, la ley no hablaría de nada.

**Respuesta.** *Lo cumplen. Y se puede pedir algo más débil, de lo que esto sale.*

**Paso 1. Qué podría ir mal.** Que el tirón llevara una división por algo que se hace cero. Entonces dependería del camino.

**Paso 2. No hay por qué dividir.** Llamo p al empuje de la pesada y q al de la floja. Los únicos números sin orientación son tres:

> p × p = −masa² (fijo)  q × q = 0 (la floja no pesa)  p × q = 0 (la pesada sigue pesando lo mismo)

*Ninguno es pequeño sin ser ya cero.* No queda nada por lo que dividir.

**Paso 3. Todas las direcciones son la misma.** Con 4 dimensiones o más, un giro de la relatividad lleva cualquier q a cualquier otra, también a una más floja. Al aflojar, cada pieza del tirón se multiplica por t⁰, t¹, t²… *Nunca por 1/t.*

**Paso 4. Qué sobrevive.** Solo t⁰, que no mira el giro de la pesada: el tirón según el momento. La pieza t¹ es la que lee el giro.

**Paso 5. En las cuerdas.** Lo he hecho con una pesada de la cuerda de 26 y con otra del lado de 10. Salen polinomios. En las cuerdas giradas, la torsión solo pone *un número delante*: q vive en las direcciones grandes, que no se tuercen.

**Qué hay que seguir pidiendo.** El paso 3 usa giros con números complejos, y con las tres cuerdas a la vez eso no se puede medir: con números reales, q sería cero. *Así que se pone a mano una frase:* cuando un choque pasa por una cuerda intermedia, se parte en dos uniones, y cada una respeta también esos giros.

**Qué cambia.** Se cambia una frase impuesta por otra *más débil*. Siguen siendo 12 condiciones y los mismos trozos. *No explica el 4 ni el 1/6.*

**Confianza:** *argumento a mano; ejemplos comprobados por código. Astra ha leído el paso 3 y su prueba, y ha dado otra más corta. Nadie más ha leído el resto.* En 4 dimensiones coincide con una fórmula publicada en 2017.

> **Pasada de cierre, 31 de diciembre de 2026.** *La primera versión (3a0f0e33) decía de más:* que la cláusula salía de la 9 y que había un trozo impuesto menos. **Las dos frases se retiran.** También son de Astra la prueba de la sección 2 y tres precisiones: potencias de √t, las dos manos en D = 4, y «una fila de longitud j».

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

## 2. El teorema de los pesos (R15861)

**La cláusula C, impuesta.** *En un polo complejo genérico, con q ≠ 0, el residuo se factoriza en vértices entre representaciones físicas, y cada vértice es covariante bajo Spin compleja en bases estándar.* No dice nada de q = 0.

**Teorema.** *Con C, D ≥ 4, M ≠ 0 y giros finitos: sobre cada rayo tq, con las bases transportadas por el empujón, V es un polinomio en t para bosones y en √t para fermiones. Su término constante es (e·p)ʲ G, con G ciega al giro, y solo existe si la blanda es un escalar o un tensor de una fila de longitud j.* En D = 4 hay una G por mano: ver abajo.

*Es una frase sobre rayos y bases transportadas. No dice que V sea un polinomio global en las componentes de q en cualquier base.*

**Preparación.** Dos reflexiones, en p y en 2p + q, llevan la segunda pesada a p. Como (2p + q)² = 4p², el cambio es polinómico: sobre v ⊥ p, v → v − (q·v)(2p + q)/(2p²). Ahora V vive en ρ, representación finita de Spin(D − 1) compleja. Esta actúa en el ortogonal de p. Con D − 1 ≥ 3 lleva cualquier vector nulo q ≠ 0 a cualquier otro.

**Prueba** *(de Astra, rehecha; sustituye a la mía, que citaba la clasificación de pesos máximos)*. Escribo a∧b para el giro v → a (b·v) − b (a·v).

1. En el ortogonal de p tomo q y n nulos, q·n = 1. **H = q∧n:** Hq = q, Hn = −n, y H anula lo perpendicular a ambos. El empujón B_t es t^H: *lleva q a tq.*
2. Para cada u unitario perpendicular a los dos, E = q∧u y F = n∧u. A mano: [H, E] = E, [H, F] = −F, [E, F] = −H. Luego (2H, E, −2F) es un sl₂.
3. E hace e → e + βq. La polarización física vive en q^⊥/q y no lo nota. Por covarianza, **E V = 0 para todo u.**
4. Parto V en pesos de H. E sube el peso en 1, así que anula cada trozo por separado. Cada trozo, de peso m, es el máximo de un sl₂ finito: **2m es entero y 2m ≥ 0.** Al aflojar, va con tᵐ. *Nunca hay potencias negativas.*
5. **Si m = 0,** el máximo de peso cero es el trivial: F V = 0 para todo u. Los E y los F juntos generan so(D − 1), porque [q∧u, n∧u′] da u∧u′ cuando u ⊥ u′. Luego ese trozo es un singlete: *no mira el giro.*
6. **m ≥ a₁.** Sea a₁ la primera fila de la parte a lo ancho de la blanda, bajo SO(D − 3). Con D ≥ 5 tomo w = u₁ + iu₂, y J el giro en ese plano, con Jw = w. q∧w y q∧w̄ anulan V, y sus sl₂ tienen por elemento diagonal H + J y H − J. En un vector de J = a₁, los pesos máximos m + a₁ y m − a₁ no son negativos. **m ≥ a₁.** *En D = 4 no hay plano a lo ancho y basta el punto 4.*
7. **Orden cero:** m = 0 pide a₁ = 0. Una polarización de filas (s₁, s₂, …) se parte con s₁ ≥ a₁ ≥ |s₂|. Con dos filas, a₁ ≥ 1: no hay orden cero. Con *una fila de longitud j* queda la potencia j de e⁰ = −e·p/M: (e·p)ʲ G. ∎

*B_t deja fija la polarización en el cociente q^⊥/q, no siempre el representante e.* Basta con eso.

**Lo que se gana, con C y sin suponer nada en q = 0:**

| Antes | Ahora |
|---|---|
| 1a, R15508: (e·p)ʲ G | punto 7; *en D = 4, además, las dos manos, abajo* |
| 1b, R15509: la mixta no tira | s₂ ≥ 1 ⇒ el vértice baja al menos como t^(s₂). *No hacen falta t, λ ni «sin duales altos»* |
| 2, R15510: los fermiones no entran | m ≥ 1/2: cada vértice lleva al menos √t, y t·A → 0 *(aquí t es el del polo, q²)* |
| La fase y el giro de core-repair1, 2.3 | los dos trozos con m = 1: q·W y q∧e·S |

### 2.1 D = 4: ¿son iguales las dos manos? (R15865)

*La órbita no lo da.* En D = 4 ningún giro que deje p y q une las manos + y −. El teorema da **G₊ y G₋, por separado.** Un ejemplo donde difieren: una carga magnética, G± = e ± ig.

**¿Se usa G₊ = G₋?** Sí, en tres sitios de core-repair1, sección 4:

| Sitio | Cómo entra |
|---|---|
| 1a (R15508) | dentro de la cláusula vieja: *un* mismo tensor V₀ para las dos manos |
| 3 (R15506): el residuo es xᴶ Q | en D = 4 el residuo es Σ_a (G₊ₐ ⊗ G₋ₐ e^(Jη) + G₋ₐ ⊗ G₊ₐ e^(−Jη)), con x ∝ cosh η |
| 4 y 5: G_a hermíticas que conmutan | usa G₊ = G₋ = G |

En 2.3 no se usa: allí se divide cada mano por su factor.

**De dónde sale.** *Para nuestro gravitón,* de la universalidad ya declarada: su tirón es el mismo número en toda cuerda, y la fase de cada mano es un convenio. *Para cualquier otra partícula de giro J ≥ 1,* de la 2, ampliando el argumento de core-rows 3.2:

1. e^(Jη) − e^(−Jη) lleva √(cosh²η − 1), que no es un polo. Tiene que irse: Q = Σ_a G₊ₐ ⊗ G₋ₐ es simétrica al cambiar los dos factores.
2. En vértices reales G₋ = G₊†. Escribo G₊ₐ en una base de matrices hermíticas, con coeficientes complejos v_(aI). Entonces Q_IJ = Σ_a v_(aI) v*_(aJ), que es hermítica; si además es simétrica, *es real.*
3. Unos vectores complejos con todos los productos reales se hacen reales con una unitaria en a. Esa unitaria solo redefine los estados de mano + (y su conjugada los de mano −).
4. En esa base G₊ₐ = G₋ₐ, hermítica. ∎ *Hay que tomar juntas todas las masas que se miren, para que la unitaria sea una sola.*

El caso magnético es coherente con esto: si *todas* las cuerdas llevan la misma proporción g/e, se quita con el paso 3; si no, quedan raíces. *Este apartado es mío y no lo ha leído nadie.*

**Qué usa de la lista.** C, que va en la 2. La 4 y la 5: giros finitos. La 3: D ≥ 4. La 9: la relatividad que C lleva a momentos complejos. *Ni la 11 ni la 12.*

**Por qué C hay que ponerla (R15866, Astra).** Con p real y masa no nula, no hay un abierto real de esta cinemática: q real obliga a q = 0. «Solo polos» más relatividad real, en cuatro cuerdas, continúan el residuo *contraído*. **Eso no prueba que cada factor sea covariante:** una base que dependa de q en un vértice, y su inversa en el otro, dejan el residuo igual. Mi primera versión daba ese paso por hecho. *C es la hipótesis que faltaba escribir. No es una deducción de la 9 real.*

**Por qué C es más débil que la cláusula vieja.** Solo habla de q ≠ 0 genérica. Que nada crezca al aflojar, y que el primer término sea común, *sale*. core-repair1, 1a y 1b, ya usaba giros complejos además de la regularidad.

**Contra lo conocido.** En D = 4, [arXiv:1709.04891](https://arxiv.org/abs/1709.04891), ecuación 4.12, da todas las posibilidades con masas iguales: Σ gᵢ x^(h+i) λ^(2i) ε^(S₁+S₂−i), con i ≥ 0. Al aflojar q, x no cambia y λ² va con t: *los mismos pesos, tⁱ,* y una x^h por mano. He leído el apartado 4.2.

**Dónde NO vale.** Con D = 3 el cono son dos rectas y la órbita se parte. Con M = 0 el argumento no sirve. Con masas distintas p·q ≠ 0 y no existe q → 0. *El paso 1 no usa ninguno de los tres aquí.*

## 3. Las cuerdas, por vértices (R15862, R15863)

**Argumento general, sin girar y giradas.** Un estado es (vibraciones de X y ψ) × (interior). A tres puntos, el acoplo se parte igual:

- **Parte grande.** Cada contracción da η o un momento, dividido por una distancia en la superficie. En la capa de masa todas las distancias se cancelan. Queda un polinomio en momentos, de grado limitado por los niveles.
- **Interior.** Un número C₁₂₃. *Los campos de torsión, las cargas internas y las sumas sobre instantones de superficie viven aquí.* No saben de q, porque q va por las direcciones grandes y éstas no se tuercen (3 y 4).

Los factores de los campos de giro y del cambio de cuadro son invariantes constantes o llevan un momento más: siguen siendo polinomios. **Estos vértices valen con momentos complejos y son covariantes uno a uno: las cuerdas cumplen C, y también la cláusula vieja.** *Esto usa la superficie vista por todos los observadores. La sección 2 no.*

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

*No he tocado core-law.*

**Condición 2, «Dicho exacto», en lugar de «y el acoplo de tres cuerdas es regular… sin duales altos»:**

> *y en cada polo complejo genérico el choque se factoriza en vértices entre partículas físicas, cada uno covariante bajo los giros complejos (Spin) en bases estándar; no se supone nada en q = 0*

**Debajo de la tabla,** en lugar de «La frase nueva de la 2 se pone, no se deduce de la 12»:

> **La frase de la 2 sobre los polos se pone; el tirón regular sale de ella (R15861, a mano).** Con las dos pesadas de igual masa no nula y D ≥ 4, al aflojar la que no pesa el vértice solo tiene potencias no negativas. Su primer término es (e·p)ʲ por una matriz que no mira el giro, y cero para simetría mixta y para fermiones. *No se deduce de la 9 real sola:* con momentos reales esa cinemática no existe, y el choque entero no fija cada vértice (Astra). En D = 4, que las dos manos tiren igual sale de «solo polos» (R15865).

**Cuenta.** 12 filas, 9 impuestas y 3 extrapoladas. *Los mismos trozos: uno se cambia por otro más débil.*

**1.5, M50-26, «Sin mirar»:** «*el tirón regular y la factorización se cumplen por argumento general (R15863); no se han calculado sus acoplos*».

## 6. Límites

1. Un autor, a mano. **Astra ha leído la sección 2, puntos 2 a 5 de la versión 3a0f0e33, y la lectura compleja; en sus palabras, «no he revisado el resto del informe».** No ha leído esta redacción, ni 2.1. *Atacaría 2.1, paso 3.*
2. Orden más bajo. A un lazo hay logaritmos de q, y nada de esto vale tal cual.
3. El argumento por vértices supone interior con energías separadas (4) y direcciones grandes sin torsión (3 y 4).
4. Calculado: un estado pesado por lado. No he calculado ningún acoplo girado, ni R-R, ni los de M50-26.
5. El programa comprueba ejemplos y pesos pequeños, con vectores; *no los espinores ni el teorema.*
6. No he revisado el resto de core-repair1. Que J lea el giro entero sigue viniendo de R15241.
7. Ejecutado: `core_regular.py` y `ruff` sobre él. En la pasada de cierre, una comprobación suelta en C⁵ de los conmutadores de la sección 2, sin guardar. Ni pytest ni Lean.

## 7. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R15860 | In step 1 the regular-coupling clause of condition 2 is used in the exclusion of a second spin (line 10) and in the leading pull (line 7); the line that reads the spin needs the next order as well, which the clause did not promise | heuristic, by reading |
| R15861 | If at a generic complex pole the residue factorises into vertices covariant under complex Spin (imposed), then for D >= 4 and two massive legs of equal mass and finite spin the coupling to a massless particle along a ray tq, in boosted bases, is a polynomial in t for bosons and in sqrt(t) for fermions; the constant term is (e.p)^j times a spin-blind matrix, one per helicity in D = 4, and vanishes for mixed symmetry and for fermions | symbolic, by hand; short proof by Astra, rederived; D = 4 agrees with arXiv:1709.04891, eq. 4.12; small weights by code |
| R15862 | Exact coupling of a graviton to the first massive symmetric tensor on a side of 24 and to the massive three-form on a side of 12: polynomials, gauge invariant, common leading term 2 (e.p) tr z1z2 and (e.p) A1.A2 | symbolic, by hand; D = 4, 5, 6, 10 by code |
| R15863 | In turned sectors the twist fields multiply the coupling by a number independent of q, since q lies along untwisted large directions; the clause holds there for all massless strings | symbolic, by hand; no twisted coupling computed |
| R15864 | Delicate cases: poles 1/(p.q) belong to four strings; B and R-R fields couple at order q; inverse powers of q+ come from the light-cone polarisation label; "without high duals" is not needed if one speaks of states | symbolic, by hand |
| R15865 | In D = 4 the leading pulls of the two helicities, G+ and G-, are not related by covariance; for spin J >= 1, tree poles only and G- = G+^dagger make them equal after a unitary change of the massless states, because the leading residue would otherwise contain sqrt(cosh^2 eta - 1) | symbolic, by hand; no reader |
| R15866 | Real relativity and "only poles" for four strings continue the contracted residue, and do not prove that each three-string vertex is covariant: a q-dependent basis on one side and its inverse on the other leave the residue unchanged | symbolic, by hand; Astra |
| R15868 | VERDICT: in condition 2 the regular-coupling clause is exchanged for a weaker imposed one, factorisation at the generic complex pole into covariant vertices, with nothing assumed at q = 0; it is not deduced from real relativity alone, and the count of rows and imposed pieces does not change | heuristic |

**Dependencias:** R15861 de ninguna; R15865 de R15861 y R15783; R15863 de R15500; R15868 de R15860 a R15866 y R15200. Libres: R15867 y R15869 a R15879.

**Enmiendas propuestas.** R15508, R15509 y R15510: «la regularidad se cambia por la factorización covariante, R15861». R15506: igual, y «en D = 4 usa R15865». R15464: añadir el texto de la sección 5 sobre M50-26.

**Mapa:** ninguna cuerda cambia de estado. Ley, tronco: *vivo*.

## 8. Siguiente paso

Quien coordine aplica la sección 5. *Nada más aquí.*
